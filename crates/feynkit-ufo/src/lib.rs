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

use feynkit_model::{Model, ModelError, ParameterCard};
use pyo3::{
    Py, PyAny, PyErr, Python,
    prelude::PyAnyMethods,
    types::{PyDict, PyDictMethods, PyModule},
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
        load_model(py, path.as_ref(), &self.options)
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
    #[error(
        "'{}' is a JSON model beyond version 1 of the model format: it has {found}, which the UFO loader would lose; read it with 'Model::from_path' (in Python 'Model(path)')",
        path.display()
    )]
    JsonModelBeyondVersionOne { path: PathBuf, found: String },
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

type DisplayNames = (Option<String>, Option<String>);

fn load_model(
    py: Python<'_>,
    path: &Path,
    options: &UfoLoadOptions,
) -> Result<LoadedModel, UfoLoadError> {
    let input_model_path = path.to_str().ok_or_else(|| UfoLoadError::NonUtf8Path {
        path: path.to_path_buf(),
    })?;
    // The Python loader creates symbols while parsing parameter expressions.
    // Declare their printers first, before even a forward reference can do so.
    let metadata_source = CString::new(include_str!("model_metadata.py")).unwrap();
    let (labels, source_model, json_model) = (|| {
        PyModule::from_code(
            py,
            &metadata_source,
            c"model_metadata.py",
            c"_model_metadata",
        )?
        .getattr("model_metadata")?
        .call1((input_model_path,))?
        .extract::<(
            Vec<(String, DisplayNames)>,
            Option<Py<PyAny>>,
            Option<String>,
        )>()
    })()
    .map_err(|source| UfoLoadError::Load { source })?;
    if let Some(json_model) = json_model {
        refuse_beyond_version_one(path, &json_model)?;
    }
    let labels: BTreeMap<_, _> = labels.into_iter().collect();
    for (name, (texname, typstname)) in &labels {
        Model::register_parameter_symbol(name, texname.as_deref(), typstname.as_deref())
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
        .set_item("input_model_path", input_model_path)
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
    let mut model_json = to_json(py, &py_model)?;
    let card_json = to_json(py, &py_card)?;

    // Preserve metadata from the captured source module. The loader restores
    // Python's import cache, which may contain another UFO with the same name.
    // Keep unknown hypercharge as null rather than inventing a zero.
    let metadata = (|| -> Result<Option<String>, PyErr> {
        let Some(module) = source_model.as_ref() else {
            return Ok(None);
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
                        // Fraction strings stay exact. Existing float-valued UFO
                        // metadata retains its decimal value; never guess a charge
                        // from PDG codes or silently round to a small denominator.
                        let value = particle.getattr(attribute)?.str()?;
                        let exact = fraction.call1((value,))?.str()?;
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
            .map(Some)
    })()
    .map_err(|source| UfoLoadError::Output { source })?;
    let enrich = || -> Result<String, serde_json::Error> {
        let mut serialized: serde_json::Value = serde_json::from_str(&model_json)?;
        let metadata: serde_json::Value =
            serde_json::from_str(metadata.as_deref().unwrap_or("{}"))?;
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
                if let Some((texname, typstname)) =
                    labels.get(parameter["name"].as_str().unwrap_or_default())
                {
                    parameter["texname"] = serde_json::to_value(texname)?;
                    parameter["typstname"] = serde_json::to_value(typstname)?;
                }
            }
        }
        serde_json::to_string(&serialized)
    };
    model_json = enrich().map_err(|source| UfoLoadError::ModelJson {
        source: source.into(),
    })?;

    // Deserialize into the standalone Rust types.
    let model =
        Model::from_json(&model_json).map_err(|source| UfoLoadError::ModelJson { source })?;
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

/// `ufo_model_loader` reads a JSON model too, and writes only keys of version 1.
/// Not all of them: version 1.0.1 drops `covariant_cut_multiplets` and the
/// `typstname` and `antitypstname` of a particle, and writes
/// `goldstoneboson: false` for a particle marked with `goldstone` or
/// `GoldstoneBoson`. This function does not refuse a model with these.
fn refuse_beyond_version_one(path: &Path, json_model: &str) -> Result<(), UfoLoadError> {
    let model = serde_json::from_str(json_model).map_err(|source| UfoLoadError::ModelJson {
        source: source.into(),
    })?;
    match Model::beyond_version_one(&model) {
        None => Ok(()),
        Some(found) => Err(UfoLoadError::JsonModelBeyondVersionOne {
            path: path.to_path_buf(),
            found,
        }),
    }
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

    use pyo3::types::{PyDict, PyModule};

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

    /// `MODEL_JSON` with one change, and what the refusal names.
    fn models_beyond_version_one() -> [(serde_json::Value, &'static str); 4] {
        let with = |change: fn(&mut serde_json::Value)| {
            let mut model = serde_json::from_str(MODEL_JSON).unwrap();
            change(&mut model);
            model
        };
        [
            (with(|m| m["schema_version"] = 2.into()), "'schema_version' 2"),
            (with(|m| m["schema_version"] = 3.into()), "'schema_version' 3"),
            (
                with(|m| m["extensions"] = serde_json::json!({"tool": {}})),
                "the key 'extensions'",
            ),
            (
                with(|m| m["particles"][0]["statistics"] = "fermionic".into()),
                "the key 'statistics' in 'particles'",
            ),
        ]
    }

    #[test]
    fn a_json_model_beyond_version_one_is_refused() {
        let path = Path::new("model.json");
        for (model, found) in models_beyond_version_one() {
            let error = refuse_beyond_version_one(path, &model.to_string()).unwrap_err();
            assert!(
                matches!(&error, UfoLoadError::JsonModelBeyondVersionOne { path: p, found: f }
                    if p == path && f == found),
                "{error}"
            );
        }
        refuse_beyond_version_one(path, MODEL_JSON).unwrap();
        let stated = MODEL_JSON.replacen('{', r#"{"schema_version":1,"#, 1);
        refuse_beyond_version_one(path, &stated).unwrap();
    }

    #[test]
    fn forwards_options_and_deserializes_json() {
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
            let model_path = directory.join("scalar.json");
            std::fs::write(&model_path, MODEL_JSON).unwrap();
            let code = format!(
                r#"
import contextlib
import sys
import types

MODEL_JSON = {MODEL_JSON:?}
CARD_JSON = '{{"mass":[2.5,0.0]}}'
seen = {{}}

class JsonValue:
    def __init__(self, value):
        self.value = value

    def to_json(self):
        return self.value

def load_model(**kwargs):
    seen.update(kwargs)
    return JsonValue(MODEL_JSON), JsonValue(CARD_JSON)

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

            let commands = PyModule::import(py, "ufo_model_loader.commands").unwrap();
            let seen = commands
                .getattr("seen")
                .unwrap()
                .cast_into::<PyDict>()
                .unwrap();
            // Such a model is refused before the UFO loader sees it.
            for (k, (model, found)) in models_beyond_version_one().into_iter().enumerate() {
                let path = directory.join(format!("beyond_{k}.json"));
                std::fs::write(&path, model.to_string()).unwrap();
                let error = loader.load(py, &path).unwrap_err();
                assert!(error.to_string().contains(found), "{error}");
                assert!(matches!(error, UfoLoadError::JsonModelBeyondVersionOne { .. }));
            }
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

            let modules = PyModule::import(py, "sys")
                .unwrap()
                .getattr("modules")
                .unwrap()
                .cast_into::<PyDict>()
                .unwrap();
            let source = PyModule::from_code(
                py,
                c"from types import SimpleNamespace\nall_parameters = [SimpleNamespace(name='ZERO'), SimpleNamespace(name='mass')]\nall_particles = [SimpleNamespace(name='s', charge=0.6666666666666666, charge_exact='2/3', Y='1/3', YRight='4/3')]",
                c"scalar.py", c"scalar",
            ).unwrap();
            modules.set_item("scalar", &source).unwrap();
            let model_directory = directory.join("scalar");
            std::fs::create_dir(&model_directory).unwrap();
            let exact = loader.load(py, &model_directory).unwrap();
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
            modules.del_item("scalar").unwrap();
            modules.del_item("ufo_model_loader.commands").unwrap();
            modules.del_item("ufo_model_loader.raw").unwrap();
            modules.del_item("ufo_model_loader.common").unwrap();
            modules.del_item("ufo_model_loader").unwrap();
            temporary.call_method0("cleanup").unwrap();
        });
    }
}
