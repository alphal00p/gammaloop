//! A thin adapter from Python's `ufo_model_loader` to [`feynkit_model`].
//!
//! The caller owns the Python interpreter. This crate neither initializes an
//! interpreter nor changes Python logging, standard output, or standard error.

#![forbid(unsafe_code)]

use std::{
    collections::BTreeMap,
    ffi::CString,
    path::{Path, PathBuf},
};

use feynkit_model::{
    Model, ModelError, ParameterCard, ParameterMathMl, quantum_number_from_float,
    quantum_number_from_json,
};
use pyo3::{
    Py, PyAny, PyErr, Python,
    prelude::PyAnyMethods,
    types::{PyDict, PyDictMethods, PyFloat, PyModule},
};
use thiserror::Error;

/// Options forwarded to `ufo_model_loader.commands.load_model`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UfoLoadOptions {
    pub restriction_name: Option<String>,
    pub simplify_model: bool,
    pub wrap_indices_in_lorentz_structures: bool,
}

impl Default for UfoLoadOptions {
    fn default() -> Self {
        Self {
            restriction_name: None,
            simplify_model: true,
            wrap_indices_in_lorentz_structures: true,
        }
    }
}

/// Configured adapter for Python's `ufo_model_loader` package.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct UfoLoader {
    options: UfoLoadOptions,
}

impl UfoLoader {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn with_options(options: UfoLoadOptions) -> Self {
        Self { options }
    }

    pub fn options(&self) -> &UfoLoadOptions {
        &self.options
    }

    pub fn restriction_name(mut self, restriction_name: impl Into<String>) -> Self {
        self.options.restriction_name = Some(restriction_name.into());
        self
    }

    pub fn simplify_model(mut self, simplify_model: bool) -> Self {
        self.options.simplify_model = simplify_model;
        self
    }

    pub fn wrap_indices_in_lorentz_structures(mut self, wrap: bool) -> Self {
        self.options.wrap_indices_in_lorentz_structures = wrap;
        self
    }

    /// Load a UFO model using an already-attached Python interpreter.
    pub fn load(
        &self,
        py: Python<'_>,
        path: impl AsRef<Path>,
    ) -> Result<LoadedModel, UfoLoadError> {
        Model::with_parameter_display_transaction(|| load_model(py, path.as_ref(), &self.options))
    }
}

/// A model and the parameter values returned by the UFO loader.
#[derive(Clone, Debug)]
pub struct LoadedModel {
    pub model: Model,
    pub parameters: ParameterCard,
    pub diagnostics: UfoLoadDiagnostics,
}

/// Requested loader inputs and counts from the normalized output.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct UfoLoadDiagnostics {
    pub source: PathBuf,
    pub options: UfoLoadOptions,
    pub order_count: usize,
    pub model_parameter_count: usize,
    pub particle_count: usize,
    pub propagator_count: usize,
    pub lorentz_structure_count: usize,
    pub coupling_count: usize,
    pub vertex_rule_count: usize,
    pub function_count: usize,
    pub form_factor_count: usize,
    pub parameter_value_count: usize,
}

/// Errors produced while loading a UFO model.
#[derive(Debug, Error)]
pub enum UfoLoadError {
    #[error("UFO model path '{}' is not valid UTF-8", path.display())]
    NonUtf8Path { path: PathBuf },
    #[error("could not import 'ufo_model_loader.commands': {source}")]
    Import {
        #[source]
        source: PyErr,
    },
    #[error("could not resolve 'ufo_model_loader.commands.load_model': {source}")]
    ResolveLoader {
        #[source]
        source: PyErr,
    },
    #[error("could not construct arguments for 'ufo_model_loader.commands.load_model': {source}")]
    Arguments {
        #[source]
        source: PyErr,
    },
    #[error("'ufo_model_loader.commands.load_model' failed: {source}")]
    Load {
        #[source]
        source: PyErr,
    },
    #[error("invalid output from 'ufo_model_loader.commands.load_model': {source}")]
    Output {
        #[source]
        source: PyErr,
    },
    #[error(
        "unsupported UFO float {value} for particle '{particle}', attribute '{attribute}'. Supply an exact fraction string such as '2/3'."
    )]
    QuantumNumber {
        particle: String,
        attribute: String,
        value: f64,
    },
    #[error("invalid model JSON field '{field}' for particle '{particle}': {source}")]
    JsonQuantumNumber {
        particle: String,
        field: &'static str,
        #[source]
        source: serde_json::Error,
    },
    /// A `.json` input that [`Model::check_json_keys`] refuses.
    #[error("invalid model file '{}': {source}", path.display())]
    SourceJson {
        path: PathBuf,
        #[source]
        source: Box<ModelError>,
    },
    /// A `.json` input of a version that has keys which `ufo_model_loader` does not know. The
    /// loader would drop them.
    #[error(
        "model file '{}' has format version {found}, but ufo_model_loader keeps only the keys of version 1. Read it with Model::from_path (Python: Model(path))",
        path.display()
    )]
    SourceVersion { path: PathBuf, found: u32 },
    /// A model that the Python loader returned and that [`Model::from_json`] refuses. The
    /// installed loader may be newer than this reader and write keys that it does not know.
    #[error(
        "could not read the model returned by ufo_model_loader {}: {source}",
        loader_version.as_deref().unwrap_or("of unknown version")
    )]
    LoaderOutput {
        loader_version: Option<String>,
        #[source]
        source: Box<ModelError>,
    },
    #[error("could not deserialize the loaded model: {source}")]
    ModelJson {
        #[source]
        source: ModelError,
    },
    #[error("could not deserialize the loaded parameter card: {source}")]
    ParameterCardJson {
        #[source]
        source: ModelError,
    },
}

type DisplayNames = (Option<String>, Option<String>, Option<String>);

// The Python loader handles restriction discovery and simplification at the original
// path. Keep the model JSON's charge tokens so it cannot round floats into strings.
type JsonParticleNumbers = BTreeMap<String, [String; 3]>;

fn json_particle_metadata(source: JsonParticleNumbers) -> Result<serde_json::Value, UfoLoadError> {
    let mut particles = serde_json::Map::new();
    for (particle, tokens) in source {
        let mut numbers = serde_json::Map::new();
        for (field, token) in ["charge", "y_charge", "y_charge_right"]
            .into_iter()
            .zip(tokens)
        {
            let value = if field != "charge" && token == "null" {
                serde_json::Value::Null
            } else {
                let number = quantum_number_from_json(&token).map_err(|source| {
                    UfoLoadError::JsonQuantumNumber {
                        particle: particle.clone(),
                        field,
                        source,
                    }
                })?;
                serde_json::Value::String(number.to_string())
            };
            numbers.insert(field.to_owned(), value);
        }
        particles.insert(particle, serde_json::Value::Object(numbers));
    }
    Ok(serde_json::json!({"particles": particles}))
}

fn load_model(
    py: Python<'_>,
    path: &Path,
    options: &UfoLoadOptions,
) -> Result<LoadedModel, UfoLoadError> {
    let input_model_path = path.to_str().ok_or_else(|| UfoLoadError::NonUtf8Path {
        path: path.to_path_buf(),
    })?;
    let metadata_source = CString::new(include_str!("model_metadata.py")).unwrap();
    // Resolve the path once, so that the file checked here is the one the Python loader opens.
    // It stays a Python string, because the folders above a relative path need not be UTF-8.
    let (metadata_module, model_path, json_text) = (|| {
        let module = PyModule::from_code(
            py,
            &metadata_source,
            c"model_metadata.py",
            c"_model_metadata",
        )?;
        let (model_path, json_text) = module
            .getattr("resolve_model_path")?
            .call1((input_model_path,))?
            .extract::<(Py<PyAny>, Option<String>)>()?;
        Ok((module, model_path, json_text))
    })()
    .map_err(|source| UfoLoadError::Load { source })?;
    // The Python loader drops the keys it does not know and accepts more values than the Rust
    // reader. Check the keys of the original text, and leave its values to the loader.
    if let Some(json) = json_text.as_deref() {
        let found = Model::check_json_keys(json).map_err(|source| UfoLoadError::SourceJson {
            path: path.to_path_buf(),
            source: Box::new(source),
        })?;
        if found > 1 {
            return Err(UfoLoadError::SourceVersion {
                path: path.to_path_buf(),
                found,
            });
        }
    }
    // The Python loader creates symbols while parsing parameter expressions.
    // Declare their printers first, before even a forward reference can do so.
    let (labels, source_model, json_particles) = metadata_module
        .getattr("model_metadata")
        .and_then(|read| read.call1((&model_path, json_text)))
        .and_then(|metadata| {
            metadata.extract::<(
                Vec<(String, DisplayNames)>,
                Option<Py<PyAny>>,
                Option<JsonParticleNumbers>,
            )>()
        })
        .map_err(|source| UfoLoadError::Load { source })?;
    // Validate the source quantum numbers before publishing parameter labels.
    // Python's own model serialization can reject a non-finite float first.
    let metadata = (|| -> Result<Result<Option<String>, UfoLoadError>, PyErr> {
        let Some(module) = source_model.as_ref() else {
            return Ok(Ok(None));
        };
        let module = module.bind(py);
        let metadata = PyDict::new(py);
        if module.hasattr("covariant_cut_multiplets")? {
            metadata.set_item(
                "covariant_cut_multiplets",
                module.getattr("covariant_cut_multiplets")?,
            )?;
        }
        let particles = PyDict::new(py);
        if module.hasattr("all_particles")? {
            let fraction = py.import("fractions")?.getattr("Fraction")?;
            for particle in module.getattr("all_particles")?.try_iter()? {
                let particle = particle?;
                let numbers = PyDict::new(py);
                if particle.hasattr("chemical_potential")?
                    && !particle.getattr("chemical_potential")?.is_none()
                {
                    numbers.set_item(
                        "chemical_potential",
                        particle.getattr("chemical_potential")?.getattr("name")?,
                    )?;
                }
                for field in ["typstname", "antitypstname"] {
                    if particle.hasattr(field)? {
                        numbers.set_item(field, particle.getattr(field)?)?;
                    }
                }
                for (field, attribute) in [
                    ("charge", "charge"),
                    ("y_charge", "Y"),
                    ("y_charge_right", "YRight"),
                ] {
                    let attribute = if field == "charge" && particle.hasattr("charge_exact")? {
                        "charge_exact"
                    } else {
                        attribute
                    };
                    if particle.hasattr(attribute)? && !particle.getattr(attribute)?.is_none() {
                        // Integers and fraction strings stay exact; never guess a
                        // charge from PDG codes. A float such as `charge = 2/3` is
                        // the fraction with denominator at most 10^6 that rounds to
                        // it. Such fractions lie at least 1e-12 apart, more than the
                        // float spacing below 4096, so at most one qualifies there.
                        let value = particle.getattr(attribute)?;
                        let exact = if value.is_instance_of::<PyFloat>() {
                            let float: f64 = value.extract()?;
                            let Some(closest) = quantum_number_from_float(float) else {
                                return Ok(Err(UfoLoadError::QuantumNumber {
                                    particle: particle.getattr("name")?.extract()?,
                                    attribute: attribute.to_owned(),
                                    value: float,
                                }));
                            };
                            closest.to_string()
                        } else {
                            fraction
                                .call1((value.str()?,))?
                                .str()?
                                .extract::<String>()?
                        };
                        numbers.set_item(field, exact)?;
                    } else {
                        numbers.set_item(field, py.None())?;
                    }
                }
                particles.set_item(particle.getattr("name")?, numbers)?;
            }
        }
        metadata.set_item("particles", particles)?;
        py.import("json")?
            .call_method1("dumps", (metadata,))?
            .extract()
            .map(|json| Ok(Some(json)))
    })()
    .map_err(|source| UfoLoadError::Output { source })??;

    let metadata = match json_particles {
        Some(particles) => json_particle_metadata(particles)?,
        None => serde_json::from_str(metadata.as_deref().unwrap_or("{}")).map_err(
            |source: serde_json::Error| UfoLoadError::ModelJson {
                source: source.into(),
            },
        )?,
    };

    let labels: BTreeMap<_, _> = labels.into_iter().collect();
    let mathml_labels = labels
        .iter()
        .map(|(name, (_, _, mathml))| ParameterMathMl::for_parameter(name, mathml.as_deref()))
        .collect::<Result<Vec<_>, _>>()
        .map_err(|source| UfoLoadError::ModelJson { source })?;
    for ((name, (texname, typstname, _)), mathml) in labels.iter().zip(&mathml_labels) {
        Model::register_parameter_display(
            name,
            texname.as_deref(),
            typstname.as_deref(),
            mathml.as_ref(),
        )
        .map_err(|source| UfoLoadError::ModelJson { source })?;
    }
    let commands = PyModule::import(py, "ufo_model_loader.commands")
        .map_err(|source| UfoLoadError::Import { source })?;
    let loader = commands
        .getattr("load_model")
        .map_err(|source| UfoLoadError::ResolveLoader { source })?;

    // kwargs: input_model_path, restriction_name, simplify_model,
    // wrap_indices_in_lorentz_structures
    let kwargs = PyDict::new(py);
    kwargs
        .set_item("input_model_path", model_path)
        .map_err(|source| UfoLoadError::Arguments { source })?;
    match options.restriction_name.as_deref() {
        Some(name) => kwargs.set_item("restriction_name", name),
        None => kwargs.set_item("restriction_name", py.None()),
    }
    .and_then(|_| kwargs.set_item("simplify_model", options.simplify_model))
    .and_then(|_| {
        kwargs.set_item(
            "wrap_indices_in_lorentz_structures",
            options.wrap_indices_in_lorentz_structures,
        )
    })
    .map_err(|source| UfoLoadError::Arguments { source })?;

    // Expect a 2-tuple: (model, input_param_card).
    let output = loader
        .call((), Some(&kwargs))
        .map_err(|source| UfoLoadError::Load { source })?;
    let (py_model, py_card): (Py<PyAny>, Py<PyAny>) = output
        .extract()
        .map_err(|source| UfoLoadError::Output { source })?;

    // to_json() -> String
    let model_json = to_json(py, &py_model)?;
    let card_json = to_json(py, &py_card)?;

    let enrich = || -> Result<String, serde_json::Error> {
        let mut serialized: serde_json::Value = serde_json::from_str(&model_json)?;
        if let Some(declaration) = metadata.get("covariant_cut_multiplets") {
            serialized["covariant_cut_multiplets"] = declaration.clone();
        }
        if let Some(particles) = serialized["particles"].as_array_mut() {
            for particle in particles {
                if let Some(numbers) =
                    metadata["particles"].get(particle["name"].as_str().unwrap_or_default())
                {
                    for field in [
                        "charge",
                        "y_charge",
                        "y_charge_right",
                        "typstname",
                        "antitypstname",
                        "chemical_potential",
                    ] {
                        if let Some(value) = numbers.get(field) {
                            particle[field] = value.clone();
                        }
                    }
                }
            }
        }
        if let Some(parameters) = serialized["parameters"].as_array_mut() {
            for parameter in parameters {
                if let Some((texname, typstname, mathmlname)) =
                    labels.get(parameter["name"].as_str().unwrap_or_default())
                {
                    parameter["texname"] = serde_json::to_value(texname)?;
                    parameter["typstname"] = serde_json::to_value(typstname)?;
                    parameter["mathmlname"] = serde_json::to_value(mathmlname)?;
                }
            }
        }
        serde_json::to_string(&serialized)
    };

    // Deserialize into the standalone Rust types.
    let model = enrich()
        .map_err(ModelError::from)
        .and_then(|model_json| Model::from_json(&model_json))
        .map_err(|source| UfoLoadError::LoaderOutput {
            loader_version: loader_version(py),
            source: Box::new(source),
        })?;
    let parameters = ParameterCard::from_json(&card_json)
        .map_err(|source| UfoLoadError::ParameterCardJson { source })?;

    let diagnostics = UfoLoadDiagnostics {
        source: path.to_path_buf(),
        options: options.clone(),
        order_count: model.orders().len(),
        model_parameter_count: model.parameters().len(),
        particle_count: model.particles().len(),
        propagator_count: model.propagators().len(),
        lorentz_structure_count: model.lorentz_structures().len(),
        coupling_count: model.couplings().len(),
        vertex_rule_count: model.vertex_rules().len(),
        function_count: model.functions().len(),
        form_factor_count: model.form_factors().len(),
        parameter_value_count: parameters.len(),
    };

    Ok(LoadedModel {
        model,
        parameters,
        diagnostics,
    })
}

/// The version of the installed loader package, if its metadata can be found.
fn loader_version(py: Python<'_>) -> Option<String> {
    PyModule::import(py, "importlib.metadata")
        .and_then(|metadata| metadata.call_method1("version", ("ufo-model-loader",)))
        .and_then(|version| version.extract())
        .ok()
}

fn to_json(py: Python<'_>, value: &Py<PyAny>) -> Result<String, UfoLoadError> {
    value
        .call_method0(py, "to_json")
        .and_then(|json| json.extract(py))
        .map_err(|source| UfoLoadError::Output { source })
}

#[cfg(test)]
mod tests {
    use std::ffi::CString;
    use std::fs;
    #[cfg(unix)]
    use std::os::unix::fs as unix_fs;
    use std::sync::Mutex;
    #[cfg(unix)]
    use std::{env, iter};

    use pyo3::Bound;
    use pyo3::types::{PyDict, PyModule};
    use serde_json::{Value, json};

    use super::*;

    const MODEL_JSON: &str = r#"{
        "name":"scalar","restriction":null,
        "orders":[{"name":"QED","expansion_order":99,"hierarchy":1}],
        "parameters":[
            {"name":"ZERO","lhablock":null,"lhacode":null,"nature":"internal","parameter_type":"real","value":[0.0,0.0],"expression":null},
            {"name":"mass","lhablock":"MASS","lhacode":[1],"nature":"external","parameter_type":"real","value":[1.0,0.0],"expression":null}
        ],
        "particles":[{"pdg_code":1,"name":"s","antiname":"s","spin":1,"color":1,"mass":"mass","width":"ZERO","texname":"s","antitexname":"s","charge":0.0,"ghost_number":0,"lepton_number":0,"y_charge":0}],
        "propagators":[],"lorentz_structures":[],"couplings":[],"vertex_rules":[]
    }"#;

    #[test]
    fn defaults_match_the_existing_loader_contract() {
        assert_eq!(UfoLoader::new(), UfoLoader::default());
        assert_eq!(
            UfoLoader::with_options(UfoLoadOptions::default()).options(),
            &UfoLoadOptions {
                restriction_name: None,
                simplify_model: true,
                wrap_indices_in_lorentz_structures: true,
            }
        );
    }

    /// The tests share one interpreter, and with it the module table that holds the loader.
    static LOADER: Mutex<()> = Mutex::new(());

    /// Run `test` in an empty directory with a Python loader that returns `commands.output`,
    /// `MODEL_JSON` unless a test replaces it, and records its arguments in `commands.seen`.
    fn with_fake_loader(test: impl FnOnce(Python<'_>, &Path, &Bound<'_, PyModule>)) {
        let _loader = LOADER.lock().unwrap();
        Python::initialize();
        Python::attach(|py| {
            let temporary = PyModule::import(py, "tempfile")
                .unwrap()
                .getattr("TemporaryDirectory")
                .unwrap()
                .call0()
                .unwrap();
            let directory = temporary
                .getattr("name")
                .unwrap()
                .extract::<PathBuf>()
                .unwrap();
            let code = format!(
                r#"
import contextlib
import sys
import types

CARD_JSON = '{{"mass":[2.5,0.0]}}'
seen = {{}}

class JsonValue:
    def __init__(self, value):
        self.value = value

    def to_json(self):
        return self.value

def load_model(**kwargs):
    seen.update(kwargs)
    return JsonValue(commands.output), JsonValue(CARD_JSON)

package = types.ModuleType("ufo_model_loader")
package.__path__ = []
common = types.ModuleType("ufo_model_loader.common")
common.DATA_PATH = ""
raw = types.ModuleType("ufo_model_loader.raw")

@contextlib.contextmanager
def imported_ufo_module(source):
    yield sys.modules[source.name]

raw.imported_ufo_module = imported_ufo_module
commands = types.ModuleType("ufo_model_loader.commands")
commands.load_model = load_model
commands.seen = seen
commands.output = {MODEL_JSON:?}
package.commands = commands
package.common = common
package.raw = raw
sys.modules["ufo_model_loader"] = package
sys.modules["ufo_model_loader.commands"] = commands
sys.modules["ufo_model_loader.common"] = common
sys.modules["ufo_model_loader.raw"] = raw
"#
            );
            PyModule::from_code(
                py,
                CString::new(code).unwrap().as_c_str(),
                c"feynkit_ufo_test.py",
                c"feynkit_ufo_test",
            )
            .unwrap();

            let commands = PyModule::import(py, "ufo_model_loader.commands").unwrap();
            test(py, &directory, &commands);

            let modules = PyModule::import(py, "sys")
                .unwrap()
                .getattr("modules")
                .unwrap()
                .cast_into::<PyDict>()
                .unwrap();
            for module in ["", ".commands", ".common", ".raw"] {
                modules
                    .del_item(format!("ufo_model_loader{module}"))
                    .unwrap();
            }
            temporary.call_method0("cleanup").unwrap();
        });
    }

    fn seen<'py>(commands: &Bound<'py, PyModule>) -> Bound<'py, PyDict> {
        commands
            .getattr("seen")
            .unwrap()
            .cast_into::<PyDict>()
            .unwrap()
    }

    #[test]
    fn forwards_options_and_deserializes_json() {
        with_fake_loader(|py, directory, commands| {
            let model_path = directory.join("scalar.json");
            fs::write(&model_path, MODEL_JSON).unwrap();

            let loader = UfoLoader::new()
                .restriction_name("massless")
                .simplify_model(false)
                .wrap_indices_in_lorentz_structures(false);
            let loaded = loader.load(py, &model_path).unwrap();
            assert_eq!(loaded.model.name(), "scalar");
            assert_eq!(loaded.parameters["mass"].re, 2.5);
            assert!(loaded.model.particle("s").unwrap().is_propagating());
            assert!(loaded.model.functions().is_empty());
            assert!(loaded.model.form_factors().is_empty());
            assert_eq!(
                loaded.diagnostics,
                UfoLoadDiagnostics {
                    source: model_path.clone(),
                    options: loader.options().clone(),
                    order_count: 1,
                    model_parameter_count: 2,
                    particle_count: 1,
                    propagator_count: 0,
                    lorentz_structure_count: 0,
                    coupling_count: 0,
                    vertex_rule_count: 0,
                    function_count: 0,
                    form_factor_count: 0,
                    parameter_value_count: 1,
                }
            );

            let seen = seen(commands);
            assert_eq!(
                seen.get_item("input_model_path")
                    .unwrap()
                    .unwrap()
                    .extract::<String>()
                    .unwrap(),
                model_path.to_str().unwrap()
            );
            assert_eq!(
                seen.get_item("restriction_name")
                    .unwrap()
                    .unwrap()
                    .extract::<String>()
                    .unwrap(),
                "massless"
            );
            assert!(
                !seen
                    .get_item("simplify_model")
                    .unwrap()
                    .unwrap()
                    .extract::<bool>()
                    .unwrap()
            );
            assert!(
                !seen
                    .get_item("wrap_indices_in_lorentz_structures")
                    .unwrap()
                    .unwrap()
                    .extract::<bool>()
                    .unwrap()
            );

            // The upstream loader can normalize a numeric JSON charge into a long
            // decimal fraction. Use the original three scalars with the direct model rules.
            let mut file_model: serde_json::Value = serde_json::from_str(MODEL_JSON).unwrap();
            file_model["particles"][0]["charge"] = (2.0 / 3.0).into();
            file_model["particles"][0]["y_charge"] = (1.0 / 3.0).into();
            file_model["particles"][0]["y_charge_right"] = serde_json::Value::Null;
            fs::write(&model_path, file_model.to_string()).unwrap();
            let file = loader.load(py, &model_path).unwrap();
            let s = file.model.particle("s").unwrap();
            assert_eq!(s.charge.to_string(), "2/3");
            assert_eq!(s.y_charge.as_ref().unwrap().to_string(), "1/3");
            assert!(s.y_charge_right.is_none());
            for (spelling, expected) in [
                ("0.5", "1/2"),
                ("1e-3", "1/1000"),
                ("1/1000001", "1/1000001"),
            ] {
                file_model["particles"][0]["charge"] = spelling.into();
                fs::write(&model_path, file_model.to_string()).unwrap();
                let file = loader.load(py, &model_path).unwrap();
                assert_eq!(
                    file.model.particle("s").unwrap().charge.to_string(),
                    expected
                );
            }
            file_model["particles"][0]["charge"] = "1/-3".into();
            fs::write(&model_path, file_model.to_string()).unwrap();
            let error = loader.load(py, &model_path).unwrap_err();
            assert!(
                error
                    .to_string()
                    .contains("field 'charge' for particle 's'")
            );
            file_model["particles"][0]["charge"] = 0.6666666.into();
            fs::write(&model_path, file_model.to_string()).unwrap();
            assert!(matches!(
                loader.load(py, &model_path),
                Err(UfoLoadError::JsonQuantumNumber { particle, field: "charge", .. })
                    if particle == "s"
            ));

            let modules = PyModule::import(py, "sys")
                .unwrap()
                .getattr("modules")
                .unwrap()
                .cast_into::<PyDict>()
                .unwrap();
            let source = PyModule::from_code(
                py,
                c"from types import SimpleNamespace\nall_parameters = [SimpleNamespace(name='ZERO'), SimpleNamespace(name='mass', mathmlname='<msub><mi>m</mi><mi>s</mi></msub>')]\nall_particles = [SimpleNamespace(name='s', charge=0.6666666666666666, charge_exact='2/3', Y='1/3', YRight='4/3')]",
                c"scalar.py", c"scalar",
            ).unwrap();
            modules.set_item("scalar", &source).unwrap();
            let model_directory = directory.join("scalar");
            fs::create_dir(&model_directory).unwrap();
            let exact = loader.load(py, &model_directory).unwrap();
            assert_eq!(
                exact
                    .model
                    .parameter("mass")
                    .unwrap()
                    .mathmlname
                    .as_ref()
                    .unwrap()
                    .as_str(),
                "<msub><mi>m</mi><mi>s</mi></msub>"
            );
            assert!(exact.model.parameter("ZERO").unwrap().mathmlname.is_none());
            let particle = exact.model.particle("s").unwrap();
            assert_eq!(particle.charge.to_string(), "2/3");
            assert_eq!(particle.y_charge.as_ref().unwrap().to_string(), "1/3");
            assert_eq!(particle.y_charge_right.as_ref().unwrap().to_string(), "4/3");
            let particle = source
                .getattr("all_particles")
                .unwrap()
                .get_item(0)
                .unwrap();
            particle.delattr("Y").unwrap();
            particle.setattr("YRight", py.None()).unwrap();
            let unknown = loader.load(py, &model_directory).unwrap();
            assert!(
                unknown
                    .model
                    .particle("s")
                    .unwrap()
                    .weak_isospin()
                    .is_none()
            );
            assert!(
                unknown
                    .model
                    .particle("s")
                    .unwrap()
                    .weak_isospin_right()
                    .is_none()
            );
            // A stock UFO model has only floats, e.g. `charge = 2/3`, `Y = 1/3`.
            particle.delattr("charge_exact").unwrap();
            particle.setattr("Y", 1.0 / 3.0).unwrap();
            particle.setattr("YRight", 4.0 / 3.0).unwrap();
            let float = loader.load(py, &model_directory).unwrap();
            let particle_s = float.model.particle("s").unwrap();
            assert_eq!(particle_s.charge.to_string(), "2/3");
            assert_eq!(particle_s.y_charge.as_ref().unwrap().to_string(), "1/3");
            assert_eq!(
                particle_s.y_charge_right.as_ref().unwrap().to_string(),
                "4/3"
            );
            assert_eq!(particle_s.weak_isospin().unwrap().to_string(), "1/2");
            assert_eq!(particle_s.weak_isospin_right().unwrap().to_string(), "0");
            // Invalid floats must fail at the source with the particle and attribute.
            seen.clear();
            for value in [0.6666666, 4096.5, f64::NAN, f64::INFINITY] {
                particle.setattr("YRight", value).unwrap();
                let error = loader.load(py, &model_directory).unwrap_err();
                assert!(
                    matches!(
                        &error,
                        UfoLoadError::QuantumNumber { particle, attribute, .. }
                            if particle == "s" && attribute == "YRight"
                    ),
                    "{error}"
                );
            }
            assert!(seen.is_empty(), "invalid source reached the Python loader");
            modules.del_item("scalar").unwrap();
        });
    }

    /// A model file with an entry in every list of the format.
    fn definition() -> Value {
        let mut definition: Value =
            serde_json::from_str(&Model::phi4().to_json().unwrap()).unwrap();
        definition["functions"] = json!([{"name": "f", "arguments": ["x"], "expression": "x"}]);
        definition["form_factors"] = json!([{"name": "F", "type": "real", "value": "f(2)"}]);
        definition
    }

    fn refusal(py: Python<'_>, path: &Path) -> String {
        UfoLoader::new().load(py, path).unwrap_err().to_string()
    }

    #[test]
    fn a_model_file_is_checked_before_the_python_loader_rewrites_it() {
        with_fake_loader(|py, directory, commands| {
            let definition = definition();
            let mut misspelled = vec![definition.clone()];
            misspelled[0]["restricton"] = json!("default");
            for (list, entries) in definition.as_object().unwrap() {
                if entries.get(0).is_some_and(Value::is_object) {
                    let mut candidate = definition.clone();
                    candidate[list][0]["restricton"] = json!("default");
                    misspelled.push(candidate);
                }
            }
            assert_eq!(misspelled.len(), 10, "the model object and its nine lists");
            let text = definition.to_string();
            let unknown = "unknown field `restricton`";
            let mut cases: Vec<(String, &str)> = misspelled
                .iter()
                .map(|candidate| (candidate.to_string(), unknown))
                .collect();
            // Python keeps the last of two equal keys and would hide the first list.
            cases.push((
                text.replacen('{', r#"{"particles":[{"restricton":null}],"#, 1),
                unknown,
            ));
            cases.push((
                text.replacen('{', r#"{"particles":[],"#, 1),
                "duplicate field `particles`",
            ));
            cases.push((
                text.replacen(r#""pdg_code""#, r#""pdg_code":7,"pdg_code""#, 1),
                "duplicate field `pdg_code`",
            ));
            cases.push((
                text.replacen('{', r#"{"schema_version":99,"schema_version":1,"#, 1),
                "duplicate field `schema_version`",
            ));
            // Another version of the format need not have the lists of this one.
            for (version, expected) in [
                (0, "unsupported model schema version 0; expected 1 or 2"),
                (3, "unsupported model schema version 3; expected 1 or 2"),
                (99, "unsupported model schema version 99; expected 1 or 2"),
            ] {
                cases.push((
                    format!(r#"{{"restricton":null,"schema_version":{version}}}"#),
                    expected,
                ));
            }
            // The loader would drop the keys of version 2, so it never sees such a file.
            let mut ordered = definition.clone();
            ordered["vertex_rules"][0]["grassmann_order"] = json!([]);
            for json in [&definition, &ordered] {
                cases.push((
                    (json.to_string()).replacen('{', r#"{"schema_version":2,"#, 1),
                    "has format version 2, but ufo_model_loader keeps only the keys of version 1. Read it with Model::from_path (Python: Model(path))",
                ));
            }
            cases.push((
                ordered.to_string(),
                r#"the key `grassmann_order` needs "schema_version": 2"#,
            ));
            for version in ["null", "1.0", "\"1\"", "-1"] {
                cases.push((
                    text.replacen('{', &format!(r#"{{"schema_version":{version},"#), 1),
                    "expected u32",
                ));
            }

            // The loader takes the suffix in any case of letters.
            for name in ["model.json", "model.JSON"] {
                let path = directory.join(name);
                for (json, expected) in &cases {
                    fs::write(&path, json).unwrap();
                    let error = refusal(py, &path);
                    assert!(error.contains(expected), "{expected}: {error}");
                    assert!(error.contains(path.to_str().unwrap()), "{error}");
                }
                assert!(seen(commands).is_empty(), "a refused file was loaded");
                for key in [
                    r#""schema_version":1"#,
                    r#""raw_ufo":{"schema_version":2}"#,
                    r#""raw_ufo_error":null"#,
                ] {
                    fs::write(&path, text.replacen('{', &format!("{{{key},"), 1)).unwrap();
                    UfoLoader::new().load(py, &path).unwrap();
                }
                seen(commands).clear();
            }
        });
    }

    #[cfg(unix)]
    #[test]
    fn the_checked_model_file_is_the_one_the_python_loader_opens() {
        with_fake_loader(|py, directory, commands| {
            // `link/../model.json` is `work/model.json` once the `..` is removed from the text,
            // as the loader does for a relative path, and `data/model.json` behind the link.
            let [work, data] = ["work", "data"].map(|name| directory.join(name));
            fs::create_dir(&work).unwrap();
            fs::create_dir_all(data.join("target")).unwrap();
            unix_fs::symlink(data.join("target"), work.join("link")).unwrap();
            let absolute = work.join("link/../model.json");
            let depth = env::current_dir().unwrap().components().count() - 1;
            let relative: PathBuf = iter::repeat_n(Path::new(".."), depth)
                .chain([absolute.strip_prefix("/").unwrap()])
                .collect();

            let charged = |charge: &str| {
                let mut model: Value = serde_json::from_str(MODEL_JSON).unwrap();
                model["particles"][0]["charge"] = json!(charge);
                model
            };
            let valid = charged("1/2");
            let mut misspelled = valid.clone();
            misspelled["particles"][0]["restricton"] = json!("default");
            for (path, opened, other, resolved) in [
                (&relative, &work, &data, &work.join("model.json")),
                (&absolute, &data, &work, &absolute),
            ] {
                // The charges are read from the file, not from the output of the Python loader.
                fs::write(opened.join("model.json"), valid.to_string()).unwrap();
                fs::write(other.join("model.json"), charged("1/4").to_string()).unwrap();
                let loaded = UfoLoader::new().load(py, path).unwrap();
                assert_eq!(
                    loaded.model.particle("s").unwrap().charge.to_string(),
                    "1/2"
                );

                fs::write(opened.join("model.json"), misspelled.to_string()).unwrap();
                fs::write(other.join("model.json"), valid.to_string()).unwrap();
                let error = refusal(py, path);
                assert!(error.contains("unknown field `restricton`"), "{error}");
                assert!(error.contains(path.to_str().unwrap()), "{error}");

                fs::write(opened.join("model.json"), valid.to_string()).unwrap();
                fs::write(other.join("model.json"), misspelled.to_string()).unwrap();
                let loaded = UfoLoader::new().load(py, path).unwrap();
                assert_eq!(&loaded.diagnostics.source, path);
                let input: PathBuf = seen(commands)
                    .get_item("input_model_path")
                    .unwrap()
                    .unwrap()
                    .extract()
                    .unwrap();
                assert_eq!(&input, resolved);
            }
        });
    }

    #[test]
    fn a_refused_loader_output_names_the_key_and_the_loader_version() {
        with_fake_loader(|py, directory, commands| {
            let path = directory.join("scalar.json");
            fs::write(&path, MODEL_JSON).unwrap();
            let mut output: Value = serde_json::from_str(MODEL_JSON).unwrap();
            output["particles"][0]["display_hint"] = json!("wavy");
            commands.setattr("output", output.to_string()).unwrap();

            // The installed package, if there is one, must not decide the result.
            let metadata = PyModule::import(py, "importlib.metadata").unwrap();
            let version = metadata.getattr("version").unwrap();
            let lookups = PyModule::from_code(
                py,
                c"
from importlib.metadata import PackageNotFoundError

def missing(name):
    raise PackageNotFoundError(name)

def installed(name):
    return {'ufo-model-loader': '1.2.3'}[name]
",
                c"lookups.py",
                c"lookups",
            )
            .unwrap();
            for (lookup, expected) in [("missing", "unknown version"), ("installed", "1.2.3")] {
                metadata
                    .setattr("version", lookups.getattr(lookup).unwrap())
                    .unwrap();
                let error = refusal(py, &path);
                assert!(error.contains("unknown field `display_hint`"), "{error}");
                assert!(error.contains(expected), "{error}");
            }
            metadata.setattr("version", version).unwrap();
        });
    }
}
