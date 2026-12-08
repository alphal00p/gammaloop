use std::{collections::BTreeMap, fs, path::Path};

use serde_json::Value;
use thiserror::Error;

use crate::{
    OrientationID, ParsedGraph, ThreeDExpression,
    surface::{HybridSurfaceID, LinearEnergyExpr},
    tree::{NodeId, Tree},
};

#[derive(Debug, Error)]
pub enum EvaluationError {
    #[error("standalone diagnostic evaluation does not yet accept thermal distribution inputs")]
    ThermalDistributionInputsUnsupported,
    #[error("invalid JSON: {0}")]
    Json(#[from] serde_json::Error),
    #[error("{0}")]
    GraphIo(#[from] crate::graph_io::GraphIoError),
    #[error("failed to read `{path}`: {source}")]
    Read {
        path: String,
        source: std::io::Error,
    },
    #[error("invalid numeric value `{0}`")]
    InvalidNumber(String),
    #[error("invalid vector JSON; expected [[...], ...]")]
    InvalidVectorJson,
    #[error("mass map must be a JSON object")]
    InvalidMassMap,
    #[error("missing mass value for `{0}`")]
    MissingMass(String),
    #[error("uniform sampling scale M is required by this expression")]
    MissingUniformScale,
    #[error("uniform sampling scale M must be nonzero")]
    ZeroUniformScale,
    #[error("expected {expected} {field}, got {actual}")]
    InputLength {
        field: &'static str,
        expected: usize,
        actual: usize,
    },
    #[error("uniform sampling scale power {power} is outside the supported range")]
    UniformScalePowerOutOfRange { power: usize },
    #[error("numerator parse error: {0}")]
    NumeratorParse(String),
    #[error("numerator evaluation error: {0}")]
    NumeratorEval(String),
    #[error(
        "residual four-dimensional denominator edge {edge_id} is outside the generated edge-energy map"
    )]
    ResidualDenominatorEdgeOutOfRange { edge_id: usize },
    #[error("residual four-dimensional denominator power {power} is outside the supported range")]
    ResidualDenominatorPowerOutOfRange { power: usize },
}

pub type Result<T> = std::result::Result<T, EvaluationError>;

#[derive(Debug, Clone)]
pub struct EvaluationInput {
    pub external_momenta: Vec<[f64; 4]>,
    pub loop_spatial_momenta: Vec<[f64; 3]>,
    pub masses: Vec<f64>,
    pub uniform_scale: Option<f64>,
}

#[derive(Debug, Clone)]
pub struct EvaluationResult {
    pub value: f64,
    pub numerator_calls: usize,
}

impl EvaluationInput {
    pub fn deterministic(
        parsed: &ParsedGraph,
        seed: u64,
        mass_overrides: &BTreeMap<String, f64>,
        uniform_scale: Option<f64>,
    ) -> Result<Self> {
        let mut rng = DeterministicRng::new(seed);
        let external_momenta = (0..parsed.external_names.len())
            .map(|_| {
                [
                    rng.uniform(-0.7, 0.7),
                    rng.uniform(-0.3, 0.3),
                    rng.uniform(-0.3, 0.3),
                    rng.uniform(-0.3, 0.3),
                ]
            })
            .collect::<Vec<_>>();
        let loop_spatial_momenta = (0..parsed.loop_names.len())
            .map(|_| {
                [
                    rng.uniform(-0.25, 0.25),
                    rng.uniform(-0.25, 0.25),
                    rng.uniform(-0.25, 0.25),
                ]
            })
            .collect::<Vec<_>>();
        let mut generated_masses = BTreeMap::<String, f64>::new();
        let masses = parsed
            .internal_edges
            .iter()
            .map(|edge| {
                if let Some(key) = &edge.mass_key {
                    mass_overrides.get(key).copied().unwrap_or_else(|| {
                        *generated_masses
                            .entry(key.clone())
                            .or_insert_with(|| round_to_6(rng.uniform(0.4, 1.3)))
                    })
                } else {
                    0.0
                }
            })
            .collect::<Vec<_>>();
        Ok(Self {
            external_momenta,
            loop_spatial_momenta,
            masses,
            uniform_scale,
        })
    }

    pub fn with_overrides(
        mut self,
        external_momenta: Option<Vec<[f64; 4]>>,
        loop_spatial_momenta: Option<Vec<[f64; 3]>>,
        mass_overrides: &BTreeMap<String, f64>,
        parsed: &ParsedGraph,
    ) -> Result<Self> {
        if let Some(external_momenta) = external_momenta {
            self.external_momenta = external_momenta;
        }
        if let Some(loop_spatial_momenta) = loop_spatial_momenta {
            self.loop_spatial_momenta = loop_spatial_momenta;
        }
        for (edge_id, edge) in parsed.internal_edges.iter().enumerate() {
            if let Some(key) = &edge.mass_key
                && let Some(value) = mass_overrides.get(key)
            {
                self.masses[edge_id] = *value;
            }
        }
        Ok(self)
    }
}
pub fn load_expression_json(path_or_json: &str) -> Result<ThreeDExpression<OrientationID>> {
    let text = if Path::new(path_or_json).is_file() {
        fs::read_to_string(path_or_json).map_err(|source| EvaluationError::Read {
            path: path_or_json.to_string(),
            source,
        })?
    } else {
        path_or_json.to_string()
    };
    let value = serde_json::from_str::<Value>(&text)?;
    if let Some(expression) = value.get("expression") {
        Ok(serde_json::from_value(expression.clone())?)
    } else {
        Ok(serde_json::from_value(value)?)
    }
}

pub fn parse_vectors4(value: Option<&str>) -> Result<Option<Vec<[f64; 4]>>> {
    let Some(value) = value else {
        return Ok(None);
    };
    parse_vectors::<4>(value).map(Some)
}

pub fn parse_vectors3(value: Option<&str>) -> Result<Option<Vec<[f64; 3]>>> {
    let Some(value) = value else {
        return Ok(None);
    };
    parse_vectors::<3>(value).map(Some)
}

pub fn parse_mass_map(value: Option<&str>, file: Option<&Path>) -> Result<BTreeMap<String, f64>> {
    let text = if let Some(path) = file {
        Some(
            fs::read_to_string(path).map_err(|source| EvaluationError::Read {
                path: path.display().to_string(),
                source,
            })?,
        )
    } else {
        value.map(str::to_string)
    };
    let Some(text) = text else {
        return Ok(BTreeMap::new());
    };
    let value = serde_json::from_str::<Value>(&text)?;
    let object = value.as_object().ok_or(EvaluationError::InvalidMassMap)?;
    object
        .iter()
        .map(|(key, value)| Ok((key.clone(), value_to_f64(value)?)))
        .collect()
}

pub fn parse_uniform_scale(value: Option<&str>) -> Result<Option<f64>> {
    let Some(value) = value else {
        return Ok(None);
    };
    let parsed = value
        .parse::<f64>()
        .map_err(|_| EvaluationError::InvalidNumber(value.to_string()))?;
    if parsed == 0.0 {
        return Err(EvaluationError::ZeroUniformScale);
    }
    Ok(Some(parsed))
}

pub fn evaluate_expression(
    parsed: &ParsedGraph,
    expression: &ThreeDExpression<OrientationID>,
    numerator_expr: &str,
    input: &EvaluationInput,
) -> Result<EvaluationResult> {
    for (field, expected, actual) in [
        (
            "external momenta",
            parsed.external_names.len(),
            input.external_momenta.len(),
        ),
        (
            "loop spatial momenta",
            parsed.loop_names.len(),
            input.loop_spatial_momenta.len(),
        ),
        ("masses", parsed.internal_edges.len(), input.masses.len()),
    ] {
        if expected != actual {
            return Err(EvaluationError::InputLength {
                field,
                expected,
                actual,
            });
        }
    }
    if input.uniform_scale == Some(0.0) {
        return Err(EvaluationError::ZeroUniformScale);
    }
    if expression
        .orientations
        .iter()
        .flat_map(|orientation| &orientation.variants)
        .any(|variant| variant.thermal_weight.medium_mode != crate::MediumMode::Vacuum)
    {
        return Err(EvaluationError::ThermalDistributionInputsUnsupported);
    }
    let numerator = NumeratorExpr::parse(numerator_expr)?;
    let evaluator = ExpressionEvaluator::new(parsed, expression, input);
    evaluator.evaluate(&numerator)
}

struct ExpressionEvaluator<'a> {
    parsed: &'a ParsedGraph,
    expression: &'a ThreeDExpression<OrientationID>,
    input: &'a EvaluationInput,
    internal_energies: Vec<f64>,
    external_energies: Vec<f64>,
}

impl<'a> ExpressionEvaluator<'a> {
    fn new(
        parsed: &'a ParsedGraph,
        expression: &'a ThreeDExpression<OrientationID>,
        input: &'a EvaluationInput,
    ) -> Self {
        let internal_energies = parsed
            .internal_edges
            .iter()
            .enumerate()
            .map(|(edge_id, edge)| {
                let spatial = edge_spatial_momentum(
                    &edge.signature,
                    &input.loop_spatial_momenta,
                    &input.external_momenta,
                );
                (spatial.iter().map(|x| x * x).sum::<f64>() + input.masses[edge_id].powi(2)).sqrt()
            })
            .collect();
        let external_energies = input
            .external_momenta
            .iter()
            .map(|momentum| momentum[0])
            .collect();
        Self {
            parsed,
            expression,
            input,
            internal_energies,
            external_energies,
        }
    }

    fn evaluate(&self, numerator: &NumeratorExpr) -> Result<EvaluationResult> {
        if self.expression_uses_uniform_scale() && self.input.uniform_scale.is_none() {
            return Err(EvaluationError::MissingUniformScale);
        }
        let mut total = 0.0;
        let mut numerator_cache = BTreeMap::<String, f64>::new();
        let mut numerator_calls = 0usize;
        for orientation in &self.expression.orientations {
            let residual_denominator_factor =
                self.expression.residual_denominators.iter().try_fold(
                    1.0,
                    |factor, denominator| {
                        let edge_id = denominator.edge_id.0;
                        let energy_map = orientation.edge_energy_map.get(edge_id).ok_or(
                            EvaluationError::ResidualDenominatorEdgeOutOfRange { edge_id },
                        )?;
                        let on_shell_energy = self.internal_energies.get(edge_id).ok_or(
                            EvaluationError::ResidualDenominatorEdgeOutOfRange { edge_id },
                        )?;
                        let power = i32::try_from(denominator.power).map_err(|_| {
                            EvaluationError::ResidualDenominatorPowerOutOfRange {
                                power: denominator.power,
                            }
                        })?;
                        let q0 = self.linear_expr_value(energy_map)?;
                        Ok::<_, EvaluationError>(
                            factor / (q0 * q0 - on_shell_energy * on_shell_energy).powi(power),
                        )
                    },
                )?;
            for variant in &orientation.variants {
                let mut denom = residual_denominator_factor * variant.prefactor.to_f64();
                for edge in &variant.half_edges {
                    denom /= 2.0 * self.internal_energies[edge.0];
                }
                if variant.uniform_scale_power > 0 {
                    let scale = self
                        .input
                        .uniform_scale
                        .ok_or(EvaluationError::MissingUniformScale)?;
                    let power = i32::try_from(variant.uniform_scale_power).map_err(|_| {
                        EvaluationError::UniformScalePowerOutOfRange {
                            power: variant.uniform_scale_power,
                        }
                    })?;
                    denom /= scale.powi(power);
                }
                denom *= self.tree_sum(&variant.denominator)?;

                let mut numerator_surface_factor = 1.0;
                for surface_id in &variant.numerator_surfaces {
                    numerator_surface_factor *= self.surface_value(*surface_id)?;
                }

                let num_key = format!(
                    "{:?}|{:?}",
                    orientation.loop_energy_map, orientation.edge_energy_map
                );
                let numerator_value = if let Some(value) = numerator_cache.get(&num_key) {
                    *value
                } else {
                    numerator_calls += 1;
                    let loop_four = self.loop_four_vectors(
                        &orientation.loop_energy_map,
                        &orientation.edge_energy_map,
                    )?;
                    let edge_four = self.edge_four_vectors(&orientation.edge_energy_map)?;
                    let value = numerator.eval(&EvalContext {
                        loops: &loop_four,
                        edges: &edge_four,
                        external: &self.input.external_momenta,
                    })?;
                    numerator_cache.insert(num_key, value);
                    value
                };
                let contribution = denom * numerator_surface_factor * numerator_value;
                total += contribution;
            }
        }
        Ok(EvaluationResult {
            value: total,
            numerator_calls,
        })
    }

    fn expression_uses_uniform_scale(&self) -> bool {
        self.expression
            .surfaces
            .linear_surface_cache
            .iter()
            .any(|surface| surface.expression.uses_uniform_scale())
            || self.expression.orientations.iter().any(|orientation| {
                orientation
                    .loop_energy_map
                    .iter()
                    .chain(&orientation.edge_energy_map)
                    .any(LinearEnergyExpr::uses_uniform_scale)
                    || orientation
                        .variants
                        .iter()
                        .any(|variant| variant.uniform_scale_power > 0)
            })
    }

    fn tree_sum(&self, tree: &Tree<HybridSurfaceID>) -> Result<f64> {
        if tree.get_num_nodes() == 0 {
            return Ok(0.0);
        }
        self.tree_node_value(tree, NodeId::root())
    }

    fn tree_node_value(&self, tree: &Tree<HybridSurfaceID>, node_id: NodeId) -> Result<f64> {
        let node = tree.get_node(node_id);
        let mut factor = match node.data {
            HybridSurfaceID::Unit => 1.0,
            HybridSurfaceID::Infinite => return Ok(0.0),
            surface_id => {
                let value = self.surface_value(surface_id)?;
                1.0 / if value == 0.0 { 1.0e-80 } else { value }
            }
        };
        if !node.children.is_empty() {
            factor *= node
                .children
                .iter()
                .map(|child| self.tree_node_value(tree, *child))
                .sum::<Result<f64>>()?;
        }
        Ok(factor)
    }

    fn surface_value(&self, surface_id: HybridSurfaceID) -> Result<f64> {
        match surface_id {
            HybridSurfaceID::Unit => Ok(1.0),
            HybridSurfaceID::Infinite => Ok(0.0),
            HybridSurfaceID::Linear(id) => self
                .linear_expr_value(&self.expression.surfaces.linear_surface_cache[id].expression),
            HybridSurfaceID::Esurface(_) | HybridSurfaceID::Hsurface(_) => {
                Err(EvaluationError::NumeratorEval(
                    "legacy non-linear surfaces are not supported by three-dimensional-reps evaluator"
                        .to_string(),
                ))
            }
        }
    }

    fn linear_expr_value(&self, expr: &LinearEnergyExpr) -> Result<f64> {
        let mut total = expr.constant.to_f64();
        for (edge_id, coeff) in &expr.internal_terms {
            total += coeff.to_f64() * self.internal_energies[edge_id.0];
        }
        for (edge_id, coeff) in &expr.external_terms {
            total += coeff.to_f64() * self.external_energies[edge_id.0];
        }
        if !expr.uniform_scale_coeff.is_zero() {
            total += expr.uniform_scale_coeff.to_f64()
                * self
                    .input
                    .uniform_scale
                    .ok_or(EvaluationError::MissingUniformScale)?;
        }
        Ok(total)
    }

    fn loop_carrier_edge(&self, loop_id: usize) -> Option<usize> {
        let loop_name = self.parsed.loop_names.get(loop_id)?;
        self.parsed
            .internal_edges
            .iter()
            .position(|edge| &edge.label == loop_name)
    }

    fn loop_four_vectors(
        &self,
        loop_energy_map: &[LinearEnergyExpr],
        edge_energy_map: &[LinearEnergyExpr],
    ) -> Result<Vec<[f64; 4]>> {
        loop_energy_map
            .iter()
            .enumerate()
            .map(|(loop_id, expr)| {
                let carrier_edge = self.loop_carrier_edge(loop_id);
                let spatial = if let Some(edge_id) = carrier_edge {
                    edge_spatial_momentum(
                        &self.parsed.internal_edges[edge_id].signature,
                        &self.input.loop_spatial_momenta,
                        &self.input.external_momenta,
                    )
                } else {
                    self.input.loop_spatial_momenta[loop_id]
                };
                let energy = if let Some(edge_id) = carrier_edge {
                    if let Some(edge_expr) = edge_energy_map.get(edge_id) {
                        self.linear_expr_value(edge_expr)?
                    } else {
                        self.linear_expr_value(expr)?
                    }
                } else {
                    self.linear_expr_value(expr)?
                };
                Ok([energy, spatial[0], spatial[1], spatial[2]])
            })
            .collect()
    }

    fn edge_four_vectors(&self, edge_energy_map: &[LinearEnergyExpr]) -> Result<Vec<[f64; 4]>> {
        edge_energy_map
            .iter()
            .enumerate()
            .map(|(edge_id, expr)| {
                let spatial = edge_spatial_momentum(
                    &self.parsed.internal_edges[edge_id].signature,
                    &self.input.loop_spatial_momenta,
                    &self.input.external_momenta,
                );
                Ok([
                    self.linear_expr_value(expr)?,
                    spatial[0],
                    spatial[1],
                    spatial[2],
                ])
            })
            .collect()
    }
}

#[derive(Debug, Clone, PartialEq)]
enum EvalValue {
    Scalar(f64),
    Vector([f64; 4]),
}

impl EvalValue {
    fn scalar(self) -> Result<f64> {
        match self {
            Self::Scalar(value) => Ok(value),
            Self::Vector(_) => Err(EvaluationError::NumeratorEval(
                "expected scalar expression".to_string(),
            )),
        }
    }
}

struct EvalContext<'a> {
    loops: &'a [[f64; 4]],
    edges: &'a [[f64; 4]],
    external: &'a [[f64; 4]],
}

#[derive(Debug, Clone)]
struct NumeratorExpr {
    root: ExprNode,
}

impl NumeratorExpr {
    fn parse(input: &str) -> Result<Self> {
        let tokens = Lexer::new(input).tokens()?;
        let mut parser = Parser::new(tokens);
        let root = parser.parse_expression(0)?;
        parser.expect_end()?;
        Ok(Self { root })
    }

    fn eval(&self, context: &EvalContext<'_>) -> Result<f64> {
        self.root.eval(context)?.scalar()
    }
}

#[derive(Debug, Clone)]
enum ExprNode {
    Number(f64),
    VectorRef(VectorKind, isize),
    ComponentRef(VectorKind, isize, usize),
    Dot(Box<ExprNode>, Box<ExprNode>),
    Neg(Box<ExprNode>),
    Add(Box<ExprNode>, Box<ExprNode>),
    Sub(Box<ExprNode>, Box<ExprNode>),
    Mul(Box<ExprNode>, Box<ExprNode>),
    Div(Box<ExprNode>, Box<ExprNode>),
    Pow(Box<ExprNode>, i32),
}

impl ExprNode {
    fn eval(&self, context: &EvalContext<'_>) -> Result<EvalValue> {
        match self {
            Self::Number(value) => Ok(EvalValue::Scalar(*value)),
            Self::VectorRef(kind, index) => Ok(EvalValue::Vector(kind.vector(context, *index)?)),
            Self::ComponentRef(kind, index, component) => {
                Ok(EvalValue::Scalar(kind.vector(context, *index)?[*component]))
            }
            Self::Dot(lhs, rhs) => {
                let EvalValue::Vector(lhs) = lhs.eval(context)? else {
                    return Err(EvaluationError::NumeratorEval(
                        "dot expects vector arguments".to_string(),
                    ));
                };
                let EvalValue::Vector(rhs) = rhs.eval(context)? else {
                    return Err(EvaluationError::NumeratorEval(
                        "dot expects vector arguments".to_string(),
                    ));
                };
                Ok(EvalValue::Scalar(
                    lhs[0] * rhs[0] - lhs[1] * rhs[1] - lhs[2] * rhs[2] - lhs[3] * rhs[3],
                ))
            }
            Self::Neg(expr) => Ok(EvalValue::Scalar(-expr.eval(context)?.scalar()?)),
            Self::Add(lhs, rhs) => Ok(EvalValue::Scalar(
                lhs.eval(context)?.scalar()? + rhs.eval(context)?.scalar()?,
            )),
            Self::Sub(lhs, rhs) => Ok(EvalValue::Scalar(
                lhs.eval(context)?.scalar()? - rhs.eval(context)?.scalar()?,
            )),
            Self::Mul(lhs, rhs) => Ok(EvalValue::Scalar(
                lhs.eval(context)?.scalar()? * rhs.eval(context)?.scalar()?,
            )),
            Self::Div(lhs, rhs) => Ok(EvalValue::Scalar(
                lhs.eval(context)?.scalar()? / rhs.eval(context)?.scalar()?,
            )),
            Self::Pow(base, exponent) => Ok(EvalValue::Scalar(
                base.eval(context)?.scalar()?.powi(*exponent),
            )),
        }
    }
}

#[derive(Debug, Clone, Copy)]
enum VectorKind {
    Loops,
    Edges,
    External,
}

impl VectorKind {
    fn from_ident(value: &str) -> Option<Self> {
        match value {
            "loops" => Some(Self::Loops),
            "edges" => Some(Self::Edges),
            "ext" => Some(Self::External),
            _ => None,
        }
    }

    fn vector(self, context: &EvalContext<'_>, index: isize) -> Result<[f64; 4]> {
        let slice = match self {
            Self::Loops => context.loops,
            Self::Edges => context.edges,
            Self::External => context.external,
        };
        let index = normalize_index(index, slice.len())?;
        Ok(slice[index])
    }
}

#[derive(Debug, Clone, PartialEq)]
enum Token {
    Number(f64),
    Ident(String),
    Integer(isize),
    Plus,
    Minus,
    Star,
    Slash,
    Pow,
    LParen,
    RParen,
    LBracket,
    RBracket,
    Comma,
    End,
}

struct Lexer<'a> {
    input: &'a str,
    chars: std::iter::Peekable<std::str::CharIndices<'a>>,
}

impl<'a> Lexer<'a> {
    fn new(input: &'a str) -> Self {
        Self {
            input,
            chars: input.char_indices().peekable(),
        }
    }

    fn tokens(mut self) -> Result<Vec<Token>> {
        let mut tokens = Vec::new();
        while let Some((_, ch)) = self.chars.peek().copied() {
            match ch {
                ch if ch.is_whitespace() => {
                    self.chars.next();
                }
                '0'..='9' | '.' => tokens.push(self.number()?),
                'a'..='z' | 'A'..='Z' | '_' => tokens.push(self.ident()),
                '+' => {
                    self.chars.next();
                    tokens.push(Token::Plus);
                }
                '-' => {
                    self.chars.next();
                    tokens.push(Token::Minus);
                }
                '*' => {
                    self.chars.next();
                    if self.chars.peek().is_some_and(|(_, next)| *next == '*') {
                        self.chars.next();
                        tokens.push(Token::Pow);
                    } else {
                        tokens.push(Token::Star);
                    }
                }
                '/' => {
                    self.chars.next();
                    tokens.push(Token::Slash);
                }
                '(' => {
                    self.chars.next();
                    tokens.push(Token::LParen);
                }
                ')' => {
                    self.chars.next();
                    tokens.push(Token::RParen);
                }
                '[' => {
                    self.chars.next();
                    tokens.push(Token::LBracket);
                }
                ']' => {
                    self.chars.next();
                    tokens.push(Token::RBracket);
                }
                ',' => {
                    self.chars.next();
                    tokens.push(Token::Comma);
                }
                _ => {
                    return Err(EvaluationError::NumeratorParse(format!(
                        "unexpected character `{ch}`"
                    )));
                }
            }
        }
        tokens.push(Token::End);
        Ok(tokens)
    }

    fn number(&mut self) -> Result<Token> {
        let start = self.chars.peek().map(|(idx, _)| *idx).unwrap_or_default();
        let mut end = start;
        let mut has_dot = false;
        while let Some((idx, ch)) = self.chars.peek().copied() {
            if ch.is_ascii_digit() {
                end = idx + ch.len_utf8();
                self.chars.next();
            } else if ch == '.' && !has_dot {
                has_dot = true;
                end = idx + 1;
                self.chars.next();
            } else {
                break;
            }
        }
        let text = &self.input[start..end];
        let value = text
            .parse::<f64>()
            .map_err(|_| EvaluationError::InvalidNumber(text.to_string()))?;
        if text.chars().all(|ch| ch.is_ascii_digit())
            && let Ok(integer) = text.parse::<isize>()
        {
            Ok(Token::Integer(integer))
        } else {
            Ok(Token::Number(value))
        }
    }

    fn ident(&mut self) -> Token {
        let start = self.chars.peek().map(|(idx, _)| *idx).unwrap_or_default();
        let mut end = start;
        while let Some((idx, ch)) = self.chars.peek().copied() {
            if ch.is_ascii_alphanumeric() || ch == '_' {
                end = idx + ch.len_utf8();
                self.chars.next();
            } else {
                break;
            }
        }
        Token::Ident(self.input[start..end].to_string())
    }
}

struct Parser {
    tokens: Vec<Token>,
    pos: usize,
}

impl Parser {
    fn new(tokens: Vec<Token>) -> Self {
        Self { tokens, pos: 0 }
    }

    fn parse_expression(&mut self, min_bp: u8) -> Result<ExprNode> {
        let mut lhs = self.parse_prefix()?;
        loop {
            let op = self.peek().clone();
            let Some((left_bp, right_bp)) = infix_binding_power(&op) else {
                break;
            };
            if left_bp < min_bp {
                break;
            }
            self.next();
            if matches!(op, Token::Pow) {
                let exponent = self.parse_signed_integer()?;
                lhs = ExprNode::Pow(Box::new(lhs), exponent);
                continue;
            }
            let rhs = self.parse_expression(right_bp)?;
            lhs = match op {
                Token::Plus => ExprNode::Add(Box::new(lhs), Box::new(rhs)),
                Token::Minus => ExprNode::Sub(Box::new(lhs), Box::new(rhs)),
                Token::Star => ExprNode::Mul(Box::new(lhs), Box::new(rhs)),
                Token::Slash => ExprNode::Div(Box::new(lhs), Box::new(rhs)),
                _ => unreachable!("binding power only returned arithmetic operators"),
            };
        }
        Ok(lhs)
    }

    fn parse_prefix(&mut self) -> Result<ExprNode> {
        match self.next().clone() {
            Token::Number(value) => Ok(ExprNode::Number(value)),
            Token::Integer(value) => Ok(ExprNode::Number(value as f64)),
            Token::Minus => Ok(ExprNode::Neg(Box::new(self.parse_expression(6)?))),
            Token::Plus => self.parse_expression(6),
            Token::LParen => {
                let expr = self.parse_expression(0)?;
                self.expect(Token::RParen)?;
                Ok(expr)
            }
            Token::Ident(ident) if ident == "dot" => {
                self.expect(Token::LParen)?;
                let lhs = self.parse_expression(0)?;
                self.expect(Token::Comma)?;
                let rhs = self.parse_expression(0)?;
                self.expect(Token::RParen)?;
                Ok(ExprNode::Dot(Box::new(lhs), Box::new(rhs)))
            }
            Token::Ident(ident) => self.parse_reference(&ident),
            other => Err(EvaluationError::NumeratorParse(format!(
                "unexpected token `{other:?}`"
            ))),
        }
    }

    fn parse_reference(&mut self, ident: &str) -> Result<ExprNode> {
        let kind = VectorKind::from_ident(ident).ok_or_else(|| {
            EvaluationError::NumeratorParse(format!("unknown identifier `{ident}`"))
        })?;
        self.expect(Token::LBracket)?;
        let vector_index = self.parse_signed_isize()?;
        self.expect(Token::RBracket)?;
        if !matches!(self.peek(), Token::LBracket) {
            return Ok(ExprNode::VectorRef(kind, vector_index));
        }
        self.expect(Token::LBracket)?;
        let component = self.parse_signed_isize()?;
        self.expect(Token::RBracket)?;
        if !(0..=3).contains(&component) {
            return Err(EvaluationError::NumeratorParse(format!(
                "four-vector component index {component} is out of range"
            )));
        }
        Ok(ExprNode::ComponentRef(
            kind,
            vector_index,
            component as usize,
        ))
    }

    fn parse_signed_integer(&mut self) -> Result<i32> {
        let sign = if matches!(self.peek(), Token::Minus) {
            self.next();
            -1
        } else {
            if matches!(self.peek(), Token::Plus) {
                self.next();
            }
            1
        };
        let mut value = match self.next().clone() {
            Token::Integer(value) => value as i64,
            Token::LParen => {
                let value = i64::from(self.parse_signed_integer()?);
                self.expect(Token::RParen)?;
                value
            }
            other => {
                return Err(EvaluationError::NumeratorParse(format!(
                    "expected integer exponent, got `{other:?}`"
                )));
            }
        };
        if matches!(self.peek(), Token::Pow) {
            self.next();
            let exponent = self.parse_signed_integer()?;
            let exponent = u32::try_from(exponent).map_err(|_| {
                EvaluationError::NumeratorParse(
                    "an exponent power must have a nonnegative integer exponent".to_string(),
                )
            })?;
            value = value.checked_pow(exponent).ok_or_else(|| {
                EvaluationError::NumeratorParse("integer exponent is out of range".to_string())
            })?;
        }
        value
            .checked_mul(sign)
            .and_then(|value| i32::try_from(value).ok())
            .ok_or_else(|| {
                EvaluationError::NumeratorParse("integer exponent is out of range".to_string())
            })
    }

    fn parse_signed_isize(&mut self) -> Result<isize> {
        let sign = if matches!(self.peek(), Token::Minus) {
            self.next();
            -1
        } else {
            if matches!(self.peek(), Token::Plus) {
                self.next();
            }
            1
        };
        let token = self.next().clone();
        match token {
            Token::Integer(value) => Ok(sign * value),
            other => Err(EvaluationError::NumeratorParse(format!(
                "expected integer index, got `{other:?}`"
            ))),
        }
    }

    fn expect(&mut self, expected: Token) -> Result<()> {
        let token = self.next().clone();
        if std::mem::discriminant(&token) == std::mem::discriminant(&expected) {
            Ok(())
        } else {
            Err(EvaluationError::NumeratorParse(format!(
                "expected `{expected:?}`, got `{token:?}`"
            )))
        }
    }

    fn expect_end(&self) -> Result<()> {
        if matches!(self.peek(), Token::End) {
            Ok(())
        } else {
            Err(EvaluationError::NumeratorParse(format!(
                "unexpected trailing token `{:?}`",
                self.peek()
            )))
        }
    }

    fn peek(&self) -> &Token {
        &self.tokens[self.pos]
    }

    fn next(&mut self) -> &Token {
        let pos = self.pos;
        self.pos += 1;
        &self.tokens[pos]
    }
}

fn infix_binding_power(token: &Token) -> Option<(u8, u8)> {
    match token {
        Token::Plus | Token::Minus => Some((1, 2)),
        Token::Star | Token::Slash => Some((3, 4)),
        Token::Pow => Some((7, 6)),
        _ => None,
    }
}

fn parse_vectors<const N: usize>(value: &str) -> Result<Vec<[f64; N]>> {
    let value = if Path::new(value).is_file() {
        fs::read_to_string(value).map_err(|source| EvaluationError::Read {
            path: value.to_string(),
            source,
        })?
    } else {
        value.to_string()
    };
    let value = serde_json::from_str::<Value>(&value)?;
    let rows = value.as_array().ok_or(EvaluationError::InvalidVectorJson)?;
    rows.iter()
        .map(|row| {
            let values = row.as_array().ok_or(EvaluationError::InvalidVectorJson)?;
            if values.len() != N {
                return Err(EvaluationError::InvalidVectorJson);
            }
            let mut out = [0.0; N];
            for (idx, value) in values.iter().enumerate() {
                out[idx] = value_to_f64(value)?;
            }
            Ok(out)
        })
        .collect()
}

fn value_to_f64(value: &Value) -> Result<f64> {
    if let Some(value) = value.as_f64() {
        return Ok(value);
    }
    if let Some(value) = value.as_str() {
        return value
            .parse::<f64>()
            .map_err(|_| EvaluationError::InvalidNumber(value.to_string()));
    }
    Err(EvaluationError::InvalidNumber(value.to_string()))
}

fn edge_spatial_momentum(
    signature: &crate::MomentumSignature,
    loop_spatial_momenta: &[[f64; 3]],
    external_momenta: &[[f64; 4]],
) -> [f64; 3] {
    let mut out = [0.0; 3];
    for (loop_id, coeff) in signature.loop_signature.iter().enumerate() {
        for (dim, item) in out.iter_mut().enumerate() {
            *item += *coeff as f64 * loop_spatial_momenta[loop_id][dim];
        }
    }
    for (external_id, coeff) in signature.external_signature.iter().enumerate() {
        for (dim, item) in out.iter_mut().enumerate() {
            *item += *coeff as f64 * external_momenta[external_id][dim + 1];
        }
    }
    out
}

fn normalize_index(index: isize, len: usize) -> Result<usize> {
    let resolved = if index < 0 {
        len as isize + index
    } else {
        index
    };
    if resolved < 0 || resolved as usize >= len {
        return Err(EvaluationError::NumeratorEval(format!(
            "index {index} is out of range for length {len}"
        )));
    }
    Ok(resolved as usize)
}

fn round_to_6(value: f64) -> f64 {
    (value * 1_000_000.0).round() / 1_000_000.0
}

#[derive(Debug, Clone)]
struct DeterministicRng {
    state: u64,
}

impl DeterministicRng {
    fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    fn uniform(&mut self, low: f64, high: f64) -> f64 {
        self.state = self
            .state
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        let unit = ((self.state >> 11) as f64) / ((1_u64 << 53) as f64);
        low + (high - low) * unit
    }
}

#[cfg(test)]
impl crate::GeneratedThreeDExpression {
    fn source_conversion(&self) -> f64 {
        if self.representation == crate::RepresentationMode::Ltd {
            return 1.0;
        }
        // Evaluation already includes positive 1/(2E) factors. Each rational
        // component needs (-1)^N and its source frame,
        // exactly as in the typed GammaLoop source adapter.
        self.energy_factor_components
            .iter()
            .fold(1.0, |factor, component| {
                factor
                    * crate::CffGlobalPrefactorSign::from_exponent(
                        component.internal_edge_ids.len(),
                    )
                    .product(component.source_frame)
                    .factor() as f64
            })
    }
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    use crate::{
        Generate3DExpressionOptions, MediumMode, MomentumSignature, NumeratorSamplingScaleMode,
        generate_3d_expression,
        generation::generate_3d_expression_from_parsed,
        graph_io::{ParsedGraphInitialStateCutEdge, ParsedGraphInternalEdge},
    };

    use super::*;

    #[test]
    fn evaluation_rejects_invalid_inputs_and_thermal_weights() {
        let parsed = crate::graph_io::test_graphs::box_graph();
        let expression = generate_3d_expression_from_parsed(&parsed, &Default::default()).unwrap();
        let input = EvaluationInput::deterministic(&parsed, 1337, &BTreeMap::new(), None).unwrap();
        assert!(
            evaluate_expression(&parsed, &expression, "1", &input)
                .unwrap()
                .value
                .is_finite()
        );
        for medium_mode in [
            MediumMode::ThermodynamicEquilibrium,
            MediumMode::ZeroTemperatureEquilibrium,
        ] {
            let thermal = generate_3d_expression_from_parsed(
                &parsed,
                &Generate3DExpressionOptions {
                    medium_mode,
                    ..Default::default()
                },
            )
            .unwrap();
            let mut later_orientation = expression.clone();
            later_orientation.orientations[OrientationID(1)].variants[0]
                .thermal_weight
                .medium_mode = medium_mode;
            let mut later_variant = expression.clone();
            let variants = &mut later_variant.orientations[OrientationID(0)].variants;
            let mut variant = variants[0].clone();
            variant.thermal_weight.medium_mode = medium_mode;
            variants.push(variant);
            for candidate in [thermal, later_orientation, later_variant] {
                assert!(matches!(
                    evaluate_expression(&parsed, &candidate, "1", &input),
                    Err(EvaluationError::ThermalDistributionInputsUnsupported)
                ));
            }
        }
        for field in ["external momenta", "loop spatial momenta", "masses"] {
            for extra in [false, true] {
                let mut malformed = input.clone();
                match field {
                    "external momenta" => {
                        if extra {
                            malformed.external_momenta.push([0.0; 4]);
                        } else {
                            malformed.external_momenta.pop();
                        }
                    }
                    "loop spatial momenta" => {
                        if extra {
                            malformed.loop_spatial_momenta.push([0.0; 3]);
                        } else {
                            malformed.loop_spatial_momenta.pop();
                        }
                    }
                    _ => {
                        if extra {
                            malformed.masses.push(1.0);
                        } else {
                            malformed.masses.pop();
                        }
                    }
                }
                assert!(matches!(
                    evaluate_expression(&parsed, &expression, "1", &malformed),
                    Err(EvaluationError::InputLength { field: rejected, .. }) if rejected == field
                ));
            }
        }
        let zero_scale = EvaluationInput {
            uniform_scale: Some(0.0),
            ..input.clone()
        };
        assert!(matches!(
            evaluate_expression(&parsed, &expression, "1", &zero_scale),
            Err(EvaluationError::ZeroUniformScale)
        ));
        let mut oversized = expression;
        oversized.orientations[OrientationID(0)].variants[0].uniform_scale_power =
            i32::MAX as usize + 1;
        let scaled = EvaluationInput {
            uniform_scale: Some(2.0),
            ..input
        };
        assert!(matches!(
            evaluate_expression(&parsed, &oversized, "1", &scaled),
            Err(EvaluationError::UniformScalePowerOutOfRange { .. })
        ));
    }

    #[test]
    fn empty_and_infinite_denominator_trees_evaluate_to_zero() {
        let parsed = crate::graph_io::test_graphs::box_graph();
        let mut expression =
            generate_3d_expression_from_parsed(&parsed, &Default::default()).unwrap();
        let input = EvaluationInput::deterministic(&parsed, 1337, &BTreeMap::new(), None).unwrap();
        for empty in [false, true] {
            for orientation in &mut expression.orientations {
                for variant in &mut orientation.variants {
                    variant.denominator = Tree::from_root(HybridSurfaceID::Infinite);
                    if empty {
                        variant.denominator.remove_node(NodeId::root());
                    }
                }
            }
            assert_eq!(
                evaluate_expression(&parsed, &expression, "1", &input)
                    .unwrap()
                    .value,
                0.0
            );
        }
    }

    #[test]
    fn unused_rank_capacity_preserves_raw_scalar_cff() {
        let parsed = ParsedGraph {
            internal_edges: (0..3)
                .map(|edge_id| ParsedGraphInternalEdge {
                    edge_id,
                    tail: 0,
                    head: 1,
                    label: format!("q{edge_id}"),
                    mass_key: Some(format!("m{edge_id}")),
                    signature: MomentumSignature {
                        loop_signature: match edge_id {
                            0 => vec![1, 0],
                            1 => vec![0, 1],
                            _ => vec![-1, -1],
                        },
                        external_signature: Vec::new(),
                    },
                    had_pow: false,
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["q0".to_string(), "q1".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: BTreeMap::from([("a".to_string(), 0), ("b".to_string(), 1)]),
        };
        let scalar = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(Vec::new()),
                ..Default::default()
            },
        )
        .unwrap();
        let bounded = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let input = EvaluationInput::deterministic(&parsed, 1337, &BTreeMap::new(), None).unwrap();
        let scalar_raw = evaluate_expression(&parsed, &scalar.expression, "1", &input)
            .unwrap()
            .value;
        let bounded_raw = evaluate_expression(&parsed, &bounded.expression, "1", &input)
            .unwrap()
            .value;
        assert_eq!(scalar.source_frame, bounded.source_frame);
        let scale = scalar_raw
            .abs()
            .max(bounded_raw.abs())
            .max(f64::MIN_POSITIVE);
        assert!((scalar_raw - bounded_raw).abs() <= 1.0e-12 * scale);
    }

    #[test]
    fn evaluator_includes_projected_residual_tree_denominators() {
        let parsed = crate::graph_io::test_graphs::pure_tree_graph();
        let expression = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                preserve_internal_edges_as_four_d_denominators: vec![0, 1],
                ..Default::default()
            },
        )
        .unwrap();
        let input = EvaluationInput {
            external_momenta: vec![[3.0, 0.1, 0.2, 0.3], [2.0, -0.2, 0.1, 0.05]],
            loop_spatial_momenta: Vec::new(),
            masses: vec![0.7, 1.1],
            uniform_scale: None,
        };

        let value = evaluate_expression(&parsed, &expression, "1", &input)
            .unwrap()
            .value;
        let edge_0_energy_squared =
            0.1_f64.powi(2) + 0.2_f64.powi(2) + 0.3_f64.powi(2) + 0.7_f64.powi(2);
        let edge_1_energy_squared =
            (-0.1_f64).powi(2) + 0.3_f64.powi(2) + 0.35_f64.powi(2) + 1.1_f64.powi(2);
        let expected = 1.0
            / ((3.0_f64.powi(2) - edge_0_energy_squared)
                * (5.0_f64.powi(2) - edge_1_energy_squared));

        assert!((value - expected).abs() < 1.0e-13);
    }

    #[test]
    fn evaluates_integer_powers_with_arithmetic_precedence() {
        let parsed = ParsedGraph {
            internal_edges: Vec::new(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: Vec::new(),
            external_names: Vec::new(),
            node_name_to_internal: BTreeMap::new(),
        };
        let generated = generate_3d_expression(&parsed, &Default::default()).unwrap();
        let input = EvaluationInput {
            external_momenta: Vec::new(),
            loop_spatial_momenta: Vec::new(),
            masses: Vec::new(),
            uniform_scale: None,
        };
        for (numerator, expected) in [
            ("-2**2", -4.0),
            ("(-2)**2", 4.0),
            ("2**3**2", 512.0),
            ("2**-2", 0.25),
            ("2**-2**2", 0.0625),
            ("2**(-2)**2", 16.0),
            ("3*-2**2+1", -11.0),
            ("1**2147483647", 1.0),
            ("1**-2147483648", 1.0),
        ] {
            assert_eq!(
                evaluate_expression(&parsed, &generated.expression, numerator, &input)
                    .unwrap()
                    .value,
                expected,
                "{numerator}"
            );
        }
        for numerator in [
            "2**2147483648",
            "2**-2147483649",
            "2**4294967296",
            "2**2**31",
            "2**-(-2097152)**3",
            "2**999999999999999999999999999999",
        ] {
            assert!(
                evaluate_expression(&parsed, &generated.expression, numerator, &input).is_err(),
                "{numerator} must reject an out-of-range exponent"
            );
        }
    }

    #[test]
    fn numerator_parser_evaluates_edge_energy_and_dot_products() {
        let expr = NumeratorExpr::parse("edges[0][0]**2 + dot(edges[-1], ext[0])").unwrap();
        let value = expr
            .eval(&EvalContext {
                loops: &[],
                edges: &[[2.0, 1.0, 0.0, 0.0], [3.0, 0.0, 1.0, 0.0]],
                external: &[[5.0, 1.0, 1.0, 1.0]],
            })
            .unwrap();
        assert_eq!(value, 18.0);
    }

    #[test]
    fn loop_energy_uses_named_emr_carrier_before_diagnostic_fallback() {
        let mut parsed = crate::graph_io::test_graphs::box_graph();
        let mut expression = ThreeDExpression::new_empty();
        let input = EvaluationInput {
            external_momenta: vec![[0.0; 4]; 3],
            loop_spatial_momenta: vec![[0.0; 3]],
            masses: vec![2.0, 3.0, 4.0, 5.0],
            uniform_scale: None,
        };
        let loop_energy_map = vec![LinearEnergyExpr::ose(
            linnet::half_edge::involution::EdgeIndex(0),
            1,
        )];
        let edge_energy_map = vec![
            LinearEnergyExpr::ose(linnet::half_edge::involution::EdgeIndex(1), 1),
            LinearEnergyExpr::zero(),
            LinearEnergyExpr::zero(),
            LinearEnergyExpr::zero(),
        ];

        let mut orientation = crate::OrientationExpression::lower_sector_unit(
            crate::expression::OrientationData::new(
                linnet::half_edge::involution::EdgeVec::from_iter(
                    [linnet::half_edge::involution::Orientation::Undirected; 4],
                ),
            ),
        );
        orientation.loop_energy_map = loop_energy_map;
        orientation.edge_energy_map = edge_energy_map;
        expression.orientations.push(orientation);
        assert_eq!(
            evaluate_expression(&parsed, &expression, "loops[0][0]", &input)
                .unwrap()
                .value,
            2.0,
        );

        parsed.internal_edges[0].label = parsed.loop_names[0].clone();
        assert_eq!(
            evaluate_expression(&parsed, &expression, "loops[0][0]", &input)
                .unwrap()
                .value,
            3.0,
        );
    }

    #[test]
    fn evaluator_requires_nonzero_uniform_scale_when_expression_uses_m() {
        let parsed = crate::graph_io::test_graphs::box_pow3_graph();
        let expression = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(3, 4)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::BeyondQuadratic,
                ..Default::default()
            },
        )
        .unwrap();
        let input = EvaluationInput::deterministic(&parsed, 1337, &BTreeMap::new(), None).unwrap();

        assert!(matches!(
            evaluate_expression(&parsed, &expression, "edges[3][0]**4", &input),
            Err(EvaluationError::MissingUniformScale)
        ));
        assert!(matches!(
            parse_uniform_scale(Some("0")),
            Err(EvaluationError::ZeroUniformScale)
        ));
    }

    #[test]
    fn initial_cut_repeated_spectator_quadratic_matches_finite_pole_identity() {
        let internal_edges = [
            (0, 1, 0, vec![0, 0, 0], vec![1], "m0"),
            (1, 0, 1, vec![1, 0, 0], vec![0], "m0"),
            (2, 0, 5, vec![-1, 0, 0], vec![1], "m0"),
            (3, 1, 3, vec![1, 0, 0], vec![-1], "m0"),
            (4, 2, 3, vec![0, 1, 0], vec![0], "m0"),
            (5, 2, 3, vec![-1, -1, 0], vec![1], "m0"),
            (6, 2, 4, vec![1, 0, 0], vec![-1], "m0"),
            (7, 4, 5, vec![0, 0, 1], vec![0], "m0"),
            (8, 4, 5, vec![1, 0, -1], vec![-1], "m1"),
        ]
        .into_iter()
        .map(
            |(edge_id, tail, head, loop_signature, external_signature, mass_key)| {
                ParsedGraphInternalEdge {
                    edge_id,
                    tail,
                    head,
                    label: format!("q{edge_id}"),
                    mass_key: Some(mass_key.to_string()),
                    signature: MomentumSignature {
                        loop_signature,
                        external_signature,
                    },
                    had_pow: false,
                }
            },
        )
        .collect();
        let parsed = ParsedGraph {
            internal_edges,
            external_edges: Vec::new(),
            initial_state_cut_edges: vec![ParsedGraphInitialStateCutEdge {
                edge_id: 0,
                external_id: 0,
                external_sign: 1,
            }],
            loop_names: vec!["e1".to_string(), "e4".to_string(), "e7".to_string()],
            external_names: vec!["p0".to_string()],
            node_name_to_internal: (0..6).map(|node| (format!("v{node}"), node)).collect(),
        };
        let expression = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(7, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        // Fix the reference phase-space point so this contour oracle does not
        // depend on the deterministic sampler's implementation.
        let input = EvaluationInput {
            external_momenta: vec![[
                -0.2653686301023406,
                0.14098500763042238,
                0.2823629161826939,
                -0.2712075895995999,
            ]],
            loop_spatial_momenta: vec![
                [
                    -0.1421248813065526,
                    -0.04007791940075217,
                    0.19529587019651612,
                ],
                [
                    -0.24818115463054136,
                    -0.04191461312692252,
                    0.06339387683175257,
                ],
                [
                    -0.23173377168670978,
                    -0.023361359037064433,
                    0.15161038669434374,
                ],
            ],
            masses: vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0],
            uniform_scale: None,
        };
        let numerator = "edges[7][0]**2";
        let value = evaluate_expression(&parsed, &expression, numerator, &input)
            .unwrap()
            .value;

        assert!(
            (value - -17.21131191349002).abs() < 1.0e-10,
            "initial-cut repeated-spectator finite-pole identity mismatch: {value}"
        );
    }

    #[test]
    fn selected_cut_through_quadratic_source_excludes_its_contact_quotient() {
        let edge = |edge_id, tail, head, loop_signature| ParsedGraphInternalEdge {
            edge_id,
            tail,
            head,
            label: format!("q{edge_id}"),
            mass_key: Some(format!("m{edge_id}")),
            signature: MomentumSignature {
                loop_signature,
                external_signature: Vec::new(),
            },
            had_pow: false,
        };
        // In q0^2/(D0 D1 D2) = 1/(D1 D2) + E0^2/(D0 D1 D2), the
        // denominator-cancelled contact has no q0 pole. A cut that requires
        // q0 must therefore retain only E0^2 times the scalar selected-cut CFF.
        let parsed = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 1, vec![1, 0]),
                edge(1, 0, 1, vec![0, 1]),
                edge(2, 1, 0, vec![-1, -1]),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["k0".to_string(), "k1".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: BTreeMap::from([("v0".to_string(), 0), ("v1".to_string(), 1)]),
        };
        let cut = [vec![linnet::half_edge::involution::EdgeIndex(0)]];
        let quadratic = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                ..Default::default()
            },
        )
        .unwrap()
        .restrict_to_cut_alternatives(&cut);
        let scalar =
            generate_3d_expression_from_parsed(&parsed, &Generate3DExpressionOptions::default())
                .unwrap()
                .restrict_to_cut_alternatives(&cut);
        let input = EvaluationInput::deterministic(&parsed, 1337, &BTreeMap::new(), None).unwrap();
        let actual = evaluate_expression(&parsed, &quadratic, "edges[0][0]**2", &input)
            .unwrap()
            .value;
        let edge_energy_squared = input.loop_spatial_momenta[0]
            .iter()
            .map(|component| component * component)
            .sum::<f64>()
            + input.masses[0].powi(2);
        let expected = evaluate_expression(&parsed, &scalar, "1", &input)
            .unwrap()
            .value
            * edge_energy_squared;
        let scale = actual.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
        assert!(
            (actual - expected).abs() <= 1.0e-12 * scale,
            "selected cut retained a contact without its required q0 pole: actual={actual:e}, expected={expected:e}"
        );
    }

    #[test]
    fn cut_aware_connected_graph_preserves_cut_surfaces() {
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    loop_signature: [i32; 2],
                    external_signature: i32,
                    mass_key: &str| {
            ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: format!("q{edge_id}"),
                mass_key: Some(mass_key.to_string()),
                signature: MomentumSignature {
                    loop_signature: loop_signature.to_vec(),
                    external_signature: vec![external_signature],
                },
                had_pow: false,
            }
        };
        // The two bubbles share vertex 0 and have independent loop momenta.
        // The initial-state cut belongs to the first bubble and supplies its
        // external energy shift.
        let parsed = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 1, [1, 0], 0, "m0"),
                edge(1, 1, 0, [1, 0], 1, "m1"),
                edge(2, 0, 2, [0, 1], 0, "m2"),
                edge(3, 2, 0, [0, 1], 0, "m3"),
                edge(4, 0, 1, [0, 0], 1, "m_cut"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: vec![ParsedGraphInitialStateCutEdge {
                edge_id: 4,
                external_id: 0,
                external_sign: 1,
            }],
            loop_names: vec!["k0".to_string(), "k1".to_string()],
            external_names: vec!["p0".to_string()],
            node_name_to_internal: (0..3).map(|node| (format!("n{node}"), node)).collect(),
        };
        let cases = [
            generate_3d_expression(
                &parsed,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(Vec::new()),
                    ..Default::default()
                },
            )
            .unwrap(),
            generate_3d_expression(
                &parsed,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(vec![(0, 2)]),
                    ..Default::default()
                },
            )
            .unwrap(),
        ];
        let cut_component = ParsedGraph {
            internal_edges: [0, 1, 4]
                .into_iter()
                .enumerate()
                .map(|(local_id, full_id)| {
                    let mut edge = parsed.internal_edges[full_id].clone();
                    edge.edge_id = local_id;
                    edge.signature.loop_signature.truncate(1);
                    edge
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: vec![ParsedGraphInitialStateCutEdge {
                edge_id: 2,
                external_id: 0,
                external_sign: 1,
            }],
            loop_names: vec!["k0".to_string()],
            external_names: parsed.external_names.clone(),
            node_name_to_internal: BTreeMap::from([("n0".to_string(), 0), ("n1".to_string(), 1)]),
        };
        let component = generate_3d_expression_from_parsed(
            &cut_component,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(Vec::new()),
                ..Default::default()
            },
        )
        .unwrap();
        let expected_cut_surfaces = component
            .surfaces
            .linear_surface_cache
            .iter()
            .filter(|surface| !surface.expression.external_terms.is_empty())
            .map(|surface| surface.expression.clone())
            .collect::<Vec<_>>();
        let connected_cut_surfaces = cases[0]
            .expression
            .surfaces
            .linear_surface_cache
            .iter()
            .filter(|surface| !surface.expression.external_terms.is_empty())
            .map(|surface| surface.expression.clone())
            .collect::<Vec<_>>();
        assert!(!expected_cut_surfaces.is_empty());
        assert!(
            expected_cut_surfaces
                .iter()
                .all(|surface| connected_cut_surfaces.contains(surface))
        );
        assert!(
            connected_cut_surfaces
                .iter()
                .all(|surface| expected_cut_surfaces.contains(surface))
        );
    }

    #[test]
    fn cut_aware_attached_uv_bubble_matches_disconnected_cff_product() {
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    loop_signature: [i32; 3],
                    external_signature: i32,
                    mass_key: &str| {
            ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: format!("q{edge_id}"),
                mass_key: Some(mass_key.to_string()),
                signature: MomentumSignature {
                    loop_signature: loop_signature.to_vec(),
                    external_signature: vec![external_signature],
                },
                had_pow: false,
            }
        };
        // This is the GL24 quartic cograph with a repeated UV bubble attached
        // at vertex 0. Incidence therefore says one connected denominator
        // graph, while the rational loop-energy rows split into the physical
        // cograph and an independent UV vector-matroid component.
        let parsed = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 3, [1, 0, 0], 0, "m0"),
                edge(1, 4, 0, [1, 0, 0], 1, "m0"),
                edge(2, 1, 2, [0, 1, 0], 0, "m0"),
                edge(3, 3, 1, [0, 1, 0], -1, "m0"),
                edge(4, 3, 4, [1, -1, 0], 1, "m0"),
                edge(5, 2, 4, [0, 1, 0], 0, "m1"),
                edge(6, 0, 1, [0, 0, 0], 1, "m_cut"),
                edge(7, 0, 5, [0, 0, 1], 0, "m_uv"),
                edge(8, 5, 0, [0, 0, 1], 0, "m_uv"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: vec![ParsedGraphInitialStateCutEdge {
                edge_id: 6,
                external_id: 0,
                external_sign: 1,
            }],
            loop_names: vec!["q1".to_string(), "q3".to_string(), "q_uv".to_string()],
            external_names: vec!["p0".to_string()],
            node_name_to_internal: (0..6).map(|node| (format!("n{node}"), node)).collect(),
        };
        let generated = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 4)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        // The lower contact contracts only the active cograph edge. The UV
        // bubble remains on its two physical occurrences and own OSE maps;
        // this structural support is independent of internal origin labels.
        let lower_contact_orientations = generated
            .expression
            .orientations
            .iter()
            .filter(|orientation| {
                orientation.variants.iter().any(|variant| {
                    variant.denominator_edges.len() == 7
                        && !variant
                            .denominator_edges
                            .contains(&linnet::half_edge::involution::EdgeIndex(0))
                        && variant
                            .denominator_edges
                            .contains(&linnet::half_edge::involution::EdgeIndex(7))
                        && variant
                            .denominator_edges
                            .contains(&linnet::half_edge::involution::EdgeIndex(8))
                })
            })
            .collect::<Vec<_>>();
        assert!(!lower_contact_orientations.is_empty());
        assert!(lower_contact_orientations.iter().all(|orientation| {
            (orientation.edge_energy_map[7]
                == LinearEnergyExpr::ose(linnet::half_edge::involution::EdgeIndex(7), -1)
                && orientation.edge_energy_map[8]
                    == LinearEnergyExpr::ose(linnet::half_edge::involution::EdgeIndex(8), 1))
                || (orientation.edge_energy_map[7]
                    == LinearEnergyExpr::ose(linnet::half_edge::involution::EdgeIndex(7), 1)
                    && orientation.edge_energy_map[8]
                        == LinearEnergyExpr::ose(linnet::half_edge::involution::EdgeIndex(8), -1))
        }));
        let quadratic_generated = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        let double_quadratic_generated = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2), (2, 2)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        let mut disconnected = parsed.clone();
        disconnected.internal_edges[7].tail = 5;
        disconnected.internal_edges[7].head = 6;
        disconnected.internal_edges[8].tail = 6;
        disconnected.internal_edges[8].head = 5;
        disconnected.node_name_to_internal =
            (0..7).map(|node| (format!("n{node}"), node)).collect();
        let disconnected_generated = generate_3d_expression(
            &disconnected,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 4)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        let disconnected_quadratic_generated = generate_3d_expression(
            &disconnected,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        let cograph = ParsedGraph {
            internal_edges: parsed.internal_edges[..7]
                .iter()
                .cloned()
                .map(|mut edge| {
                    edge.signature.loop_signature.truncate(2);
                    edge
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: parsed.initial_state_cut_edges.clone(),
            loop_names: parsed.loop_names[..2].to_vec(),
            external_names: parsed.external_names.clone(),
            node_name_to_internal: (0..5).map(|node| (format!("n{node}"), node)).collect(),
        };
        let cograph_double_quadratic_generated = generate_3d_expression(
            &cograph,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2), (2, 2)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::None,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(
            generated
                .expression
                .orientations
                .iter()
                .flat_map(|orientation| &orientation.variants)
                .any(|variant| !variant
                    .denominator_edges
                    .contains(&linnet::half_edge::involution::EdgeIndex(0)))
        );
        for seed in [17, 1337, 9100] {
            let input = EvaluationInput::deterministic(
                &parsed,
                seed,
                &BTreeMap::from([
                    ("m0".to_string(), 0.0),
                    ("m1".to_string(), 0.1),
                    ("m_cut".to_string(), 1.0),
                    ("m_uv".to_string(), 20.0),
                ]),
                None,
            )
            .unwrap();
            let numerator = "edges[0][0]**4";
            let cograph_input = EvaluationInput {
                external_momenta: input.external_momenta.clone(),
                loop_spatial_momenta: input.loop_spatial_momenta[..2].to_vec(),
                masses: input.masses[..7].to_vec(),
                uniform_scale: None,
            };
            let uv_energy = (input.loop_spatial_momenta[2]
                .iter()
                .map(|component| component * component)
                .sum::<f64>()
                + input.masses[7].powi(2))
            .sqrt();
            let repeated_bubble_factor = 1.0 / (4.0 * uv_energy.powi(3));
            let disconnected_value = evaluate_expression(
                &disconnected,
                &disconnected_generated.expression,
                numerator,
                &input,
            )
            .unwrap()
            .value
                * disconnected_generated.source_frame.factor() as f64;
            let generalized =
                evaluate_expression(&parsed, &generated.expression, numerator, &input)
                    .unwrap()
                    .value
                    * generated.source_frame.factor() as f64;
            let scale = generalized
                .abs()
                .max(disconnected_value.abs())
                .max(f64::MIN_POSITIVE);
            assert!(
                (generalized - disconnected_value).abs() <= 1.0e-10 * scale,
                "cut-aware attached-UV-bubble quartic product differs from its disconnected CFF product at seed {seed}: connected={generalized:e}, disconnected={disconnected_value:e}"
            );
            let quadratic_numerator = "edges[0][0]**2";
            let quadratic = evaluate_expression(
                &parsed,
                &quadratic_generated.expression,
                quadratic_numerator,
                &input,
            )
            .unwrap()
            .value
                * quadratic_generated.source_frame.factor() as f64;
            let disconnected_quadratic = evaluate_expression(
                &disconnected,
                &disconnected_quadratic_generated.expression,
                quadratic_numerator,
                &input,
            )
            .unwrap()
            .value
                * disconnected_quadratic_generated.source_frame.factor() as f64;
            let quadratic_scale = quadratic
                .abs()
                .max(disconnected_quadratic.abs())
                .max(f64::MIN_POSITIVE);
            assert!(
                (quadratic - disconnected_quadratic).abs() <= 1.0e-10 * quadratic_scale,
                "cut-aware attached-UV-bubble quadratic contact differs from its disconnected CFF product at seed {seed}: connected={quadratic:e}, disconnected={disconnected_quadratic:e}"
            );

            let double_quadratic_numerator = "edges[0][0]**2*edges[2][0]**2";
            let double_quadratic = evaluate_expression(
                &parsed,
                &double_quadratic_generated.expression,
                double_quadratic_numerator,
                &input,
            )
            .unwrap()
            .value
                * double_quadratic_generated.source_frame.factor() as f64;
            let cograph_double_quadratic = evaluate_expression(
                &cograph,
                &cograph_double_quadratic_generated.expression,
                double_quadratic_numerator,
                &cograph_input,
            )
            .unwrap()
            .value
                * cograph_double_quadratic_generated.source_frame.factor() as f64
                * repeated_bubble_factor;
            let double_quadratic_scale = double_quadratic
                .abs()
                .max(cograph_double_quadratic.abs())
                .max(f64::MIN_POSITIVE);
            assert!(
                (double_quadratic - cograph_double_quadratic).abs()
                    <= 1.0e-10 * double_quadratic_scale,
                "cut-aware attached-UV-bubble double-quadratic recursion differs from its cograph CFF times the repeated bubble at seed {seed}: generated={double_quadratic:e}, cograph generated times bubble={cograph_double_quadratic:e}, full source frame={} cograph source frame={}",
                double_quadratic_generated.source_frame.factor(),
                cograph_double_quadratic_generated.source_frame.factor(),
            );
        }
    }

    #[test]
    fn higher_power_cff_is_invariant_under_nonzero_uniform_scale() {
        let parsed = crate::graph_io::test_graphs::box_pow3_graph();
        let expression = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(3, 4)]),
                numerator_sampling_scale: NumeratorSamplingScaleMode::BeyondQuadratic,
                ..Default::default()
            },
        )
        .unwrap();
        let mut input =
            EvaluationInput::deterministic(&parsed, 1337, &BTreeMap::new(), Some(0.75)).unwrap();
        let first = evaluate_expression(&parsed, &expression, "edges[3][0]**4", &input)
            .unwrap()
            .value;
        input.uniform_scale = Some(2.25);
        let second = evaluate_expression(&parsed, &expression, "edges[3][0]**4", &input)
            .unwrap()
            .value;
        let scale = first.abs().max(second.abs()).max(1.0e-14);

        assert!(
            (first - second).abs() <= 1.0e-9 * scale,
            "higher-power CFF changed with auxiliary M: {first:e} vs {second:e}"
        );
    }

    #[test]
    fn repeated_cubic_pole_with_squared_denominator_numerator_pinches_to_simple_pole() {
        let repeated = crate::graph_io::test_graphs::box_pow3_graph();
        let simple = crate::graph_io::test_graphs::box_graph();
        let repeated_expression = generate_3d_expression_from_parsed(
            &repeated,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(3, 4)]),
                ..Default::default()
            },
        )
        .unwrap();
        let simple_expression = generate_3d_expression_from_parsed(
            &simple,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(Vec::new()),
                ..Default::default()
            },
        )
        .unwrap();
        let repeated_input = EvaluationInput::deterministic(
            &repeated,
            1337,
            &BTreeMap::from([
                ("m1".to_string(), 0.41),
                ("m2".to_string(), 0.53),
                ("m3".to_string(), 0.67),
                ("m4".to_string(), 0.7),
            ]),
            None,
        )
        .unwrap();
        let simple_input = EvaluationInput {
            masses: repeated_input.masses[..4].to_vec(),
            ..repeated_input.clone()
        };
        let repeated_value = evaluate_expression(
            &repeated,
            &repeated_expression,
            "(dot(edges[3],edges[3])-0.49)**2",
            &repeated_input,
        )
        .unwrap()
        .value;
        let simple_value = evaluate_expression(&simple, &simple_expression, "1", &simple_input)
            .unwrap()
            .value;
        let scale = repeated_value
            .abs()
            .max(simple_value.abs())
            .max(f64::MIN_POSITIVE);

        assert!(
            (repeated_value - simple_value).abs() <= 1.0e-11 * scale,
            "D(q)^2 / D(q)^3 did not pinch to 1 / D(q): repeated={repeated_value:e}, simple={simple_value:e}"
        );
    }

    #[test]
    fn repeated_quintic_channel_denominator_factors_lower_to_quartic_and_cubic_channels() {
        let repeated_channel = |power: usize, reverse_last: bool| ParsedGraph {
            internal_edges: (0..power)
                .map(|edge_id| {
                    let mut tail = edge_id;
                    let mut head = (edge_id + 1) % power;
                    let mut loop_sign = 1;
                    if reverse_last && edge_id + 1 == power {
                        std::mem::swap(&mut tail, &mut head);
                        loop_sign = -1;
                    }
                    ParsedGraphInternalEdge {
                        edge_id,
                        tail,
                        head,
                        label: format!("q{edge_id}"),
                        mass_key: Some("m".to_string()),
                        signature: MomentumSignature {
                            loop_signature: vec![loop_sign],
                            external_signature: Vec::new(),
                        },
                        had_pow: false,
                    }
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["q0".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: (0..power).map(|node| (format!("v{node}"), node)).collect(),
        };
        let generate = |parsed: &ParsedGraph, degree, numerator_sampling_scale| {
            generate_3d_expression(
                parsed,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(vec![(0, degree)]),
                    numerator_sampling_scale,
                    ..Default::default()
                },
            )
            .unwrap()
        };
        // Compare denominator cancellation after restoring each source's
        // signed contour; removing one occurrence changes its source parity.
        let source_frame = |graph: &ParsedGraph, generated: &crate::GeneratedThreeDExpression| {
            crate::CffGlobalPrefactorSign::from_exponent(
                graph.denominator_internal_edge_ids().len(),
            )
            .product(generated.source_frame)
            .factor() as f64
        };

        let mut diagnostics = Vec::new();
        let mut failures = Vec::new();
        for (sampling_mode, uniform_scale) in [
            (NumeratorSamplingScaleMode::None, None),
            (NumeratorSamplingScaleMode::BeyondQuadratic, Some(0.91)),
            (NumeratorSamplingScaleMode::BeyondQuadratic, Some(1.37)),
        ] {
            for reverse_last in [false, true] {
                let graphs = [5, 4, 3].map(|power| repeated_channel(power, reverse_last));
                let generated = [
                    generate(&graphs[0], 6, sampling_mode),
                    generate(&graphs[1], 4, sampling_mode),
                    generate(&graphs[2], 2, sampling_mode),
                ];
                let distributed = [
                    generate_3d_expression(
                        &graphs[0],
                        &Generate3DExpressionOptions {
                            energy_degree_bounds: Some(vec![
                                (0, 2),
                                (1, 1),
                                (2, 1),
                                (3, 1),
                                (4, 1),
                            ]),
                            numerator_sampling_scale: sampling_mode,
                            ..Default::default()
                        },
                    )
                    .unwrap(),
                    generate_3d_expression(
                        &graphs[1],
                        &Generate3DExpressionOptions {
                            energy_degree_bounds: Some(vec![(0, 1), (1, 1), (2, 1), (3, 1)]),
                            numerator_sampling_scale: sampling_mode,
                            ..Default::default()
                        },
                    )
                    .unwrap(),
                ];
                for (point, loop_spatial_momentum) in [
                    [0.31, -0.47, 0.83],
                    [-0.59, 0.23, 1.07],
                    [1.19, -0.71, 0.43],
                ]
                .into_iter()
                .enumerate()
                {
                    let inputs = [5, 4, 3].map(|power| EvaluationInput {
                        external_momenta: Vec::new(),
                        loop_spatial_momenta: vec![loop_spatial_momentum],
                        masses: vec![0.73; power],
                        uniform_scale,
                    });
                    let denominator = "dot(edges[0],edges[0])-0.5329";
                    for (label, quintic_numerator, lower_numerator, lower_index, expected_zero) in [
                        (
                            "D(q)*q0^4 / D(q)^5 = q0^4 / D(q)^4",
                            format!("({denominator})*edges[0][0]**4"),
                            "edges[0][0]**4",
                            1,
                            false,
                        ),
                        (
                            "D(q)*q0^3 / D(q)^5 = q0^3 / D(q)^4",
                            format!("({denominator})*edges[0][0]**3"),
                            "edges[0][0]**3",
                            1,
                            true,
                        ),
                        (
                            "D(q)^2*q0^2 / D(q)^5 = q0^2 / D(q)^3",
                            format!("({denominator})**2*edges[0][0]**2"),
                            "edges[0][0]**2",
                            2,
                            false,
                        ),
                    ] {
                        let raw_quintic = evaluate_expression(
                            &graphs[0],
                            &generated[0].expression,
                            &quintic_numerator,
                            &inputs[0],
                        )
                        .unwrap()
                        .value;
                        let raw_lower = evaluate_expression(
                            &graphs[lower_index],
                            &generated[lower_index].expression,
                            lower_numerator,
                            &inputs[lower_index],
                        )
                        .unwrap()
                        .value;
                        let quintic = raw_quintic * source_frame(&graphs[0], &generated[0]);
                        let lower =
                            raw_lower * source_frame(&graphs[lower_index], &generated[lower_index]);
                        let scale = quintic.abs().max(lower.abs()).max(f64::MIN_POSITIVE);
                        let diagnostic = format!(
                            "{label} with {sampling_mode:?}, M={uniform_scale:?}, point {point}, reverse_last={reverse_last}: quintic={quintic:e}, lower={lower:e}, GammaLoop source frames=({}, {})",
                            source_frame(&graphs[0], &generated[0]),
                            source_frame(&graphs[lower_index], &generated[lower_index]),
                        );
                        // The convergent odd-energy numerator integrates to zero.
                        // Check both routes against that independent zero oracle;
                        // nonzero identities use only relative error.
                        let matches_identity = if expected_zero {
                            quintic.abs().max(lower.abs()) <= 1.0e-10
                        } else {
                            (quintic - lower).abs() <= 1.0e-10 * scale
                        };
                        if !(quintic.is_finite() && lower.is_finite() && matches_identity) {
                            failures.push(diagnostic.clone());
                        }
                        diagnostics.push(diagnostic);
                    }

                    // Mirror the exact-source minimax plan: the retained
                    // quartic uses four distinct occurrences, while the two
                    // temporal factors of D(q) use the fifth occurrence and
                    // one already carrying a retained factor.
                    let physical_energy = |occurrence: usize, power: usize| {
                        if reverse_last && occurrence + 1 == power {
                            format!("(-edges[{occurrence}][0])")
                        } else {
                            format!("edges[{occurrence}][0]")
                        }
                    };
                    let retained = |power: usize| {
                        (0..4)
                            .map(|occurrence| {
                                format!("({}+0.37)", physical_energy(occurrence, power))
                            })
                            .collect::<Vec<_>>()
                            .join("*")
                    };
                    let common_numerator = format!(
                        "({}*{}+dot(edges[0],edges[0])-edges[0][0]**2-0.5329)*{}",
                        physical_energy(4, 5),
                        physical_energy(0, 5),
                        retained(5),
                    );
                    let lower_numerator = retained(4);
                    let common = evaluate_expression(
                        &graphs[0],
                        &distributed[0].expression,
                        &common_numerator,
                        &inputs[0],
                    )
                    .unwrap()
                    .value
                        * source_frame(&graphs[0], &distributed[0]);
                    let lower = evaluate_expression(
                        &graphs[1],
                        &distributed[1].expression,
                        &lower_numerator,
                        &inputs[1],
                    )
                    .unwrap()
                    .value
                        * source_frame(&graphs[1], &distributed[1]);
                    let scale = common.abs().max(lower.abs()).max(f64::MIN_POSITIVE);
                    let diagnostic = format!(
                        "distributed exact plan with {sampling_mode:?}, M={uniform_scale:?}, point {point}, reverse_last={reverse_last}: common={common:e}, lower={lower:e}, common numerator={common_numerator}, lower numerator={lower_numerator}"
                    );
                    if !(common.is_finite()
                        && lower.is_finite()
                        && (common - lower).abs() <= 1.0e-10 * scale)
                    {
                        failures.push(diagnostic.clone());
                    }
                    diagnostics.push(diagnostic);
                }
            }
        }
        assert!(
            failures.is_empty(),
            "failures:\n{}\nall diagnostics:\n{}",
            failures.join("\n"),
            diagnostics.join("\n")
        );
    }

    #[test]
    fn repeated_quintic_rank_eight_denominator_pinches_match_lower_channels() {
        let repeated_channel = |power: usize| ParsedGraph {
            internal_edges: (0..power)
                .map(|edge_id| ParsedGraphInternalEdge {
                    edge_id,
                    tail: edge_id,
                    head: (edge_id + 1) % power,
                    label: format!("q{edge_id}"),
                    mass_key: Some("m".to_string()),
                    signature: MomentumSignature {
                        loop_signature: vec![1],
                        external_signature: Vec::new(),
                    },
                    had_pow: false,
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["q0".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: (0..power).map(|node| (format!("v{node}"), node)).collect(),
        };
        let graphs = [5, 4, 3, 2].map(repeated_channel);

        for (sampling_mode, uniform_scale) in [
            (NumeratorSamplingScaleMode::None, None),
            (NumeratorSamplingScaleMode::BeyondQuadratic, Some(0.91)),
            (NumeratorSamplingScaleMode::BeyondQuadratic, Some(1.37)),
        ] {
            let common = generate_3d_expression(
                &graphs[0],
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(vec![(0, 8)]),
                    numerator_sampling_scale: sampling_mode,
                    ..Default::default()
                },
            )
            .unwrap();
            let lowers = [6, 4, 2].map(|degree| {
                generate_3d_expression(
                    &graphs[4 - degree / 2],
                    &Generate3DExpressionOptions {
                        energy_degree_bounds: Some(vec![(0, degree)]),
                        numerator_sampling_scale: sampling_mode,
                        ..Default::default()
                    },
                )
                .unwrap()
            });

            for (point, loop_spatial_momentum) in [
                [0.31, -0.47, 0.83],
                [-0.59, 0.23, 1.07],
                [1.19, -0.71, 0.43],
            ]
            .into_iter()
            .enumerate()
            {
                let common_input = EvaluationInput {
                    external_momenta: Vec::new(),
                    loop_spatial_momenta: vec![loop_spatial_momentum],
                    masses: vec![0.73; 5],
                    uniform_scale,
                };
                let denominator = "dot(edges[0],edges[0])-0.5329";

                for (pinched_factors, lower) in (1..=3).zip(&lowers) {
                    let energy_degree = 8 - 2 * pinched_factors;
                    let common_numerator =
                        format!("({denominator})**{pinched_factors}*edges[0][0]**{energy_degree}");
                    let lower_numerator = format!("edges[0][0]**{energy_degree}");
                    let common_value = evaluate_expression(
                        &graphs[0],
                        &common.expression,
                        &common_numerator,
                        &common_input,
                    )
                    .unwrap()
                    .value
                        * crate::CffGlobalPrefactorSign::from_exponent(
                            graphs[0].denominator_internal_edge_ids().len(),
                        )
                        .product(common.source_frame)
                        .factor() as f64;
                    let lower_input = EvaluationInput {
                        masses: vec![0.73; 5 - pinched_factors],
                        ..common_input.clone()
                    };
                    let lower_value = evaluate_expression(
                        &graphs[pinched_factors],
                        &lower.expression,
                        &lower_numerator,
                        &lower_input,
                    )
                    .unwrap()
                    .value
                        * crate::CffGlobalPrefactorSign::from_exponent(
                            graphs[pinched_factors]
                                .denominator_internal_edge_ids()
                                .len(),
                        )
                        .product(lower.source_frame)
                        .factor() as f64;
                    let scale = common_value
                        .abs()
                        .max(lower_value.abs())
                        .max(f64::MIN_POSITIVE);
                    assert!(
                        (common_value - lower_value).abs() <= 1.0e-10 * scale,
                        "rank-eight quintic lowering failed with {sampling_mode:?}, M={uniform_scale:?}, point={point}, pinches={pinched_factors}: common={common_value:e}, lower={lower_value:e}"
                    );
                }
            }
        }
    }

    #[test]
    fn repeated_sextic_cycle_exact_mapper_dispatch_lowers_to_quintic_cycle() {
        let repeated_cycle = |power: usize| {
            let (endpoints, node_name_to_internal) = match power {
                6 => (
                    vec![(0, 4), (1, 5), (2, 3), (3, 1), (4, 2), (5, 0)],
                    [
                        ("__gammaloop_exact_power_0_0", 5),
                        ("__gammaloop_exact_power_0_1", 1),
                        ("__gammaloop_exact_power_0_2", 3),
                        ("__gammaloop_exact_power_0_3", 2),
                        ("n0", 0),
                        ("n1", 4),
                    ]
                    .into_iter()
                    .map(|(name, node)| (name.to_string(), node))
                    .collect(),
                ),
                5 => (
                    vec![(0, 3), (1, 4), (2, 1), (3, 2), (4, 0)],
                    [
                        ("__gammaloop_exact_power_0_0", 4),
                        ("__gammaloop_exact_power_0_1", 1),
                        ("__gammaloop_exact_power_0_2", 2),
                        ("n0", 0),
                        ("n1", 3),
                    ]
                    .into_iter()
                    .map(|(name, node)| (name.to_string(), node))
                    .collect(),
                ),
                _ => unreachable!("the exact-source oracle only uses P6 and P5"),
            };
            ParsedGraph {
                internal_edges: endpoints
                    .into_iter()
                    .enumerate()
                    .map(|(edge_id, (tail, head))| ParsedGraphInternalEdge {
                        edge_id,
                        tail,
                        head,
                        label: format!("__gammaloop_exact_edge_{edge_id}"),
                        mass_key: Some("1".to_string()),
                        signature: MomentumSignature {
                            loop_signature: vec![-1],
                            external_signature: Vec::new(),
                        },
                        had_pow: false,
                    })
                    .collect(),
                external_edges: Vec::new(),
                initial_state_cut_edges: Vec::new(),
                loop_names: vec!["ell0".to_string()],
                external_names: Vec::new(),
                node_name_to_internal,
            }
        };
        let sextic = repeated_cycle(6);
        let quintic = repeated_cycle(5);
        let mut failures = Vec::new();
        for (sampling_mode, uniform_scale) in [
            (NumeratorSamplingScaleMode::None, None),
            (NumeratorSamplingScaleMode::BeyondQuadratic, Some(0.91)),
            (NumeratorSamplingScaleMode::BeyondQuadratic, Some(1.37)),
        ] {
            let split = generate_3d_expression(
                &sextic,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(vec![(1, 2), (2, 1), (3, 1), (4, 1), (5, 1)]),
                    numerator_sampling_scale: sampling_mode,
                    ..Default::default()
                },
            )
            .unwrap();
            let coherent = generate_3d_expression(
                &sextic,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(vec![(1, 1), (2, 1), (3, 1), (4, 1), (5, 2)]),
                    numerator_sampling_scale: sampling_mode,
                    ..Default::default()
                },
            )
            .unwrap();
            let lower = generate_3d_expression(
                &quintic,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(vec![(1, 1), (2, 1), (3, 1), (4, 1)]),
                    numerator_sampling_scale: sampling_mode,
                    ..Default::default()
                },
            )
            .unwrap();
            let retained = (1..=4)
                .map(|occurrence| format!("(-edges[{occurrence}][0]+0.37)"))
                .collect::<Vec<_>>()
                .join("*");
            let spatial_mass = "dot(edges[5],edges[5])-edges[5][0]**2-1.0";
            let split_numerator =
                format!("((-edges[5][0])*(-edges[1][0])+{spatial_mass})*{retained}");
            let coherent_numerator = format!("((-edges[5][0])**2+{spatial_mass})*{retained}");

            for (point, loop_spatial_momentum) in [
                [0.31, -0.47, 0.83],
                [-0.59, 0.23, 1.07],
                [1.19, -0.71, 0.43],
            ]
            .into_iter()
            .enumerate()
            {
                let sextic_input = EvaluationInput {
                    external_momenta: Vec::new(),
                    loop_spatial_momenta: vec![loop_spatial_momentum],
                    masses: vec![1.0; 6],
                    uniform_scale,
                };
                let quintic_input = EvaluationInput {
                    masses: vec![1.0; 5],
                    ..sextic_input.clone()
                };
                let split_value = evaluate_expression(
                    &sextic,
                    &split.expression,
                    &split_numerator,
                    &sextic_input,
                )
                .unwrap()
                .value
                    * crate::CffGlobalPrefactorSign::from_exponent(
                        sextic.denominator_internal_edge_ids().len(),
                    )
                    .product(split.source_frame)
                    .factor() as f64;
                let coherent_value = evaluate_expression(
                    &sextic,
                    &coherent.expression,
                    &coherent_numerator,
                    &sextic_input,
                )
                .unwrap()
                .value
                    * crate::CffGlobalPrefactorSign::from_exponent(
                        sextic.denominator_internal_edge_ids().len(),
                    )
                    .product(coherent.source_frame)
                    .factor() as f64;
                let lower_value =
                    evaluate_expression(&quintic, &lower.expression, &retained, &quintic_input)
                        .unwrap()
                        .value
                        * crate::CffGlobalPrefactorSign::from_exponent(
                            quintic.denominator_internal_edge_ids().len(),
                        )
                        .product(lower.source_frame)
                        .factor() as f64;
                for (label, candidate) in [
                    ("split denominator", split_value),
                    ("coherent denominator", coherent_value),
                ] {
                    let scale = candidate
                        .abs()
                        .max(lower_value.abs())
                        .max(f64::MIN_POSITIVE);
                    if !(candidate.is_finite()
                        && lower_value.is_finite()
                        && (candidate - lower_value).abs() <= 1.0e-10 * scale)
                    {
                        failures.push(format!(
                            "{label}, {sampling_mode:?}, M={uniform_scale:?}, point={point}: common={candidate:e}, lower={lower_value:e}, common numerator={split_numerator}, coherent numerator={coherent_numerator}"
                        ));
                    }
                }
            }
        }
        assert!(failures.is_empty(), "failures:\n{}", failures.join("\n"));
    }

    #[test]
    fn repeated_quintic_channel_lowers_inside_a_mixed_cograph_product() {
        let mixed_channel = |power: usize, reverse_uv: bool, join_incidence: bool| ParsedGraph {
            internal_edges: [
                ParsedGraphInternalEdge {
                    edge_id: 0,
                    tail: 0,
                    head: 1,
                    label: "c0".to_string(),
                    mass_key: Some("mc0".to_string()),
                    signature: MomentumSignature {
                        loop_signature: vec![1, 0],
                        external_signature: Vec::new(),
                    },
                    had_pow: false,
                },
                ParsedGraphInternalEdge {
                    edge_id: 1,
                    tail: 1,
                    head: 0,
                    label: "c1".to_string(),
                    mass_key: Some("mc1".to_string()),
                    signature: MomentumSignature {
                        loop_signature: vec![1, 0],
                        external_signature: Vec::new(),
                    },
                    had_pow: false,
                },
            ]
            .into_iter()
            .chain((0..power).map(|occurrence| {
                let uv_node = |position| {
                    if join_incidence && position == 0 {
                        0
                    } else {
                        position + 2
                    }
                };
                let endpoints = (uv_node(occurrence), uv_node((occurrence + 1) % power));
                ParsedGraphInternalEdge {
                    edge_id: occurrence + 2,
                    tail: if reverse_uv { endpoints.1 } else { endpoints.0 },
                    head: if reverse_uv { endpoints.0 } else { endpoints.1 },
                    label: format!("u{occurrence}"),
                    mass_key: Some("muv".to_string()),
                    signature: MomentumSignature {
                        loop_signature: vec![0, if reverse_uv { -1 } else { 1 }],
                        external_signature: Vec::new(),
                    },
                    had_pow: false,
                }
            }))
            .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["kc".to_string(), "kuv".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: (0..power + 2)
                .map(|node| (format!("v{node}"), node))
                .collect(),
        };
        let mut failures = Vec::new();
        for join_incidence in [false, true] {
            for reverse_uv in [false, true] {
                let graphs = [
                    mixed_channel(5, reverse_uv, join_incidence),
                    mixed_channel(4, reverse_uv, join_incidence),
                ];
                let generated = [
                    generate_3d_expression(
                        &graphs[0],
                        &Generate3DExpressionOptions {
                            energy_degree_bounds: Some(vec![(0, 1), (2, 6)]),
                            numerator_sampling_scale: NumeratorSamplingScaleMode::BeyondQuadratic,
                            ..Default::default()
                        },
                    )
                    .unwrap(),
                    generate_3d_expression(
                        &graphs[1],
                        &Generate3DExpressionOptions {
                            energy_degree_bounds: Some(vec![(0, 1), (2, 4)]),
                            numerator_sampling_scale: NumeratorSamplingScaleMode::BeyondQuadratic,
                            ..Default::default()
                        },
                    )
                    .unwrap(),
                ];
                let origins = generated
                    .iter()
                    .map(|generated| {
                        generated
                            .expression
                            .orientations
                            .iter()
                            .flat_map(|orientation| &orientation.variants)
                            .filter_map(|variant| variant.origin.clone())
                            .collect::<std::collections::BTreeSet<_>>()
                    })
                    .collect::<Vec<_>>();
                for (point, (cograph_momentum, uv_momentum)) in [
                    ([0.31, -0.47, 0.83], [-0.59, 0.23, 1.07]),
                    ([-0.41, 0.73, 0.29], [1.19, -0.71, 0.43]),
                    ([0.67, 0.37, -0.53], [-0.89, 1.13, 0.17]),
                ]
                .into_iter()
                .enumerate()
                {
                    let inputs = [5, 4].map(|power| EvaluationInput {
                        external_momenta: Vec::new(),
                        loop_spatial_momenta: vec![cograph_momentum, uv_momentum],
                        masses: [0.41, 0.67]
                            .into_iter()
                            .chain(std::iter::repeat_n(0.73, power))
                            .collect(),
                        uniform_scale: Some(0.91),
                    });
                    let common = evaluate_expression(
                        &graphs[0],
                        &generated[0].expression,
                        "(dot(edges[2],edges[2])-0.5329)*edges[2][0]**4",
                        &inputs[0],
                    )
                    .unwrap()
                    .value
                        * crate::CffGlobalPrefactorSign::from_exponent(
                            graphs[0].denominator_internal_edge_ids().len(),
                        )
                        .product(generated[0].source_frame)
                        .factor() as f64;
                    let lower = evaluate_expression(
                        &graphs[1],
                        &generated[1].expression,
                        "edges[2][0]**4",
                        &inputs[1],
                    )
                    .unwrap()
                    .value
                        * crate::CffGlobalPrefactorSign::from_exponent(
                            graphs[1].denominator_internal_edge_ids().len(),
                        )
                        .product(generated[1].source_frame)
                        .factor() as f64;
                    let scale = common.abs().max(lower.abs()).max(f64::MIN_POSITIVE);
                    if !(common.is_finite()
                        && lower.is_finite()
                        && (common - lower).abs() <= 1.0e-10 * scale)
                    {
                        failures.push(format!(
                        "factorized UV cancellation, join_incidence={join_incidence}, reverse_uv={reverse_uv}, point {point}: common={common:e}, lower={lower:e}, ratio={}, common source frame={}, lower source frame={}, origins={origins:?}",
                        common / lower,
                        generated[0].source_frame.factor(),
                        generated[1].source_frame.factor(),
                    ));
                    }
                }
            }
        }
        assert!(failures.is_empty(), "{}", failures.join("\n"));
    }

    #[test]
    fn lower_sector_powered_pole_contact_reconstructs_numerator_derivatives() {
        // Cancel D_z through the numerator, then integrate only the retained
        // convergent denominator coordinates with quotient C_z[D_z/D_z]=1.
        // This does not assign a value to the divergent real-energy integral.
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    label: &str,
                    loop_signature: Vec<i32>,
                    mass_key: &str| {
            crate::graph_io::ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: label.to_string(),
                mass_key: Some(mass_key.to_string()),
                signature: crate::MomentumSignature {
                    loop_signature,
                    external_signature: Vec::new(),
                },
                had_pow: false,
            }
        };
        let parsed = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 0, "z", vec![0, 0, 1], "mz"),
                edge(1, 0, 3, "r", vec![1, -1, 0], "mr"),
                edge(2, 0, 1, "q2", vec![1, 1, 0], "mq"),
                edge(3, 1, 2, "q3", vec![1, 1, 0], "mq"),
                edge(4, 2, 0, "q4", vec![1, 1, 0], "mq"),
                edge(5, 3, 4, "r1", vec![1, -1, 0], "mr"),
                edge(6, 4, 0, "r2", vec![1, -1, 0], "mr"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["k0".to_string(), "k1".to_string(), "k2".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: (0..5).map(|node| (format!("n{node}"), node)).collect(),
        };
        let contact = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                // z^2 is carried by edge 0, while k0*k1 is bounded by the
                // independent r and q edge-energy coordinates.
                energy_degree_bounds: Some(vec![(0, 2), (1, 2), (2, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let scalar_contact = generate_3d_expression_from_parsed(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                ..Default::default()
            },
        )
        .unwrap();

        let input = EvaluationInput {
            external_momenta: Vec::new(),
            loop_spatial_momenta: vec![[0.0; 3]; 3],
            masses: vec![0.73, 1.11, 0.89, 0.89, 0.89, 1.11, 1.11],
            uniform_scale: None,
        };
        let actual = evaluate_expression(
            &parsed,
            &contact,
            "(dot(edges[0],edges[0])-0.5329)*(edges[2][0]**2-edges[1][0]**2)/4",
            &input,
        )
        .unwrap()
        .value;
        let actual_q_squared = evaluate_expression(
            &parsed,
            &contact,
            "(dot(edges[0],edges[0])-0.5329)*edges[2][0]**2",
            &input,
        )
        .unwrap()
        .value;
        let actual_r_squared = evaluate_expression(
            &parsed,
            &contact,
            "(dot(edges[0],edges[0])-0.5329)*edges[1][0]**2",
            &input,
        )
        .unwrap()
        .value;
        let parent_scalar = evaluate_expression(
            &parsed,
            &scalar_contact,
            "(dot(edges[0],edges[0])-0.5329)",
            &input,
        )
        .unwrap()
        .value;

        let residual = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 3, "r", vec![1, 0], "mr"),
                edge(1, 3, 4, "r1", vec![1, 0], "mr"),
                edge(2, 4, 0, "r2", vec![1, 0], "mr"),
                edge(3, 0, 1, "q1", vec![0, 1], "mq"),
                edge(4, 1, 2, "q2", vec![0, 1], "mq"),
                edge(5, 2, 0, "q3", vec![0, 1], "mq"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["r0".to_string(), "q0".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: (0..5).map(|node| (format!("n{node}"), node)).collect(),
        };
        let residual_scalar_expression = generate_3d_expression_from_parsed(
            &residual,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(Vec::new()),
                ..Default::default()
            },
        )
        .unwrap();
        let residual_scalar = evaluate_expression(
            &residual,
            &residual_scalar_expression,
            "1",
            &EvaluationInput {
                external_momenta: Vec::new(),
                loop_spatial_momenta: vec![[0.0; 3]; 2],
                masses: vec![1.11, 1.11, 1.11, 0.89, 0.89, 0.89],
                uniform_scale: None,
            },
        )
        .unwrap()
        .value;

        let source = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2), (1, 2), (2, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let parent_frame = crate::CffGlobalPrefactorSign::from_exponent(
            parsed.denominator_internal_edge_ids().len(),
        )
        .product(source.source_frame)
        .factor() as f64;
        let residual_source =
            generate_3d_expression(&residual, &Generate3DExpressionOptions::default()).unwrap();
        let residual_frame = crate::CffGlobalPrefactorSign::from_exponent(
            residual.denominator_internal_edge_ids().len(),
        )
        .product(residual_source.source_frame)
        .factor() as f64;
        assert_eq!(parent_frame, -1.0);
        assert_eq!(residual_frame, -1.0);
        let actual = parent_frame * actual;
        let actual_q_squared = parent_frame * actual_q_squared;
        let actual_r_squared = parent_frame * actual_r_squared;
        let parent_scalar = parent_frame * parent_scalar;
        let residual_scalar = residual_frame * residual_scalar;
        // The quotient functional uses dr dq; the retained half-coefficient
        // maps are algebraic and do not assert dr dq = dk0 dk1.
        // At z contact, k0*k1=(q^2-r^2)/4. Three ordinary denominators in
        // each of the r and q channels keep every energy subcycle convergent,
        // while both quadratic source factors retain their sampled value and
        // beta=2 numerator derivative.
        let er = 1.11_f64;
        let eq = 0.89_f64;
        let i2_r = -1.0 / (4.0 * er.powi(3));
        let i3_r = 3.0 / (16.0 * er.powi(5));
        let i2_q = -1.0 / (4.0 * eq.powi(3));
        let i3_q = 3.0 / (16.0 * eq.powi(5));
        let sampled_value = i3_r * (eq.powi(2) - er.powi(2)) * i3_q / 4.0;
        let numerator_derivative = (i3_r * i2_q - i2_r * i3_q) / 4.0;
        let expected = sampled_value + numerator_derivative;
        let expected_q_squared = i3_r * (i2_q + eq.powi(2) * i3_q);
        let expected_r_squared = (i2_r + er.powi(2) * i3_r) * i3_q;

        assert!(parent_scalar.is_sign_positive());
        assert!(residual_scalar.is_sign_positive());
        assert!((parent_scalar - residual_scalar).abs() < 1.0e-13);
        assert!((residual_scalar - i3_r * i3_q).abs() < 1.0e-13);
        assert!(sampled_value.is_sign_negative());
        assert!(numerator_derivative.is_sign_positive());
        assert!(
            (actual_q_squared - expected_q_squared).abs() < 1.0e-13,
            "q-squared contact {actual_q_squared} differs from analytic {expected_q_squared}"
        );
        assert!(
            (actual_r_squared - expected_r_squared).abs() < 1.0e-13,
            "r-squared contact {actual_r_squared} differs from analytic {expected_r_squared}"
        );
        assert!(
            (actual - expected).abs() < 1.0e-13,
            "rank-projected contact {actual} differs from analytic {expected}"
        );
    }

    #[test]
    fn rank_projected_constant_contact_preserves_surviving_rank_frame() {
        // Extract the constant Euclidean quotient in z, C_z[z²/D_z]=1,
        // then integrate only the retained convergent denominator coordinates.
        // This does not assign a value to the divergent real-energy integral.
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    label: &str,
                    loop_signature: Vec<i32>,
                    mass_key: &str| {
            crate::graph_io::ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: label.to_string(),
                mass_key: Some(mass_key.to_string()),
                signature: crate::MomentumSignature {
                    loop_signature,
                    external_signature: Vec::new(),
                },
                had_pow: false,
            }
        };
        let parent = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 0, "z", vec![0, 1], "mz"),
                edge(1, 0, 1, "q1", vec![1, 0], "mq"),
                edge(2, 1, 0, "q2", vec![1, 0], "mq"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["kq".to_string(), "kz".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: BTreeMap::from([("n0".to_string(), 0), ("n1".to_string(), 1)]),
        };
        let options = Generate3DExpressionOptions {
            energy_degree_bounds: Some(vec![(0, 2)]),
            ..Default::default()
        };
        let generated = generate_3d_expression(&parent, &options).unwrap();
        let bounded_component = generated
            .energy_factor_components
            .iter()
            .find(|component| component.internal_edge_ids.contains(&0))
            .expect("the rank-projected edge must retain a bounded energy-factor component");
        assert_eq!(
            bounded_component.ownership,
            crate::CffEnergyFactorOwnership::VariantLocal,
            "the rank-projected contact must keep its bounded energy factors variant-local"
        );
        let parent_frame = crate::CffGlobalPrefactorSign::from_exponent(
            parent.denominator_internal_edge_ids().len(),
        )
        .product(generated.source_frame)
        .factor() as f64;
        assert_eq!(parent_frame, 1.0);
        let projected = generated.expression;
        let parent_input = EvaluationInput {
            external_momenta: Vec::new(),
            loop_spatial_momenta: vec![[0.0; 3]; 2],
            masses: vec![0.73, 0.89, 0.89],
            uniform_scale: None,
        };
        let projected_value = evaluate_expression(
            &parent,
            &projected,
            "dot(edges[0],edges[0])-0.5329",
            &parent_input,
        )
        .unwrap()
        .value;
        let residual = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 1, "q1", vec![1], "mq"),
                edge(1, 1, 0, "q2", vec![1], "mq"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["kq".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: BTreeMap::from([("n0".to_string(), 0), ("n1".to_string(), 1)]),
        };
        let residual_source =
            generate_3d_expression(&residual, &Generate3DExpressionOptions::default()).unwrap();
        let residual_value = evaluate_expression(
            &residual,
            &residual_source.expression,
            "1",
            &EvaluationInput {
                external_momenta: Vec::new(),
                loop_spatial_momenta: vec![[0.0; 3]],
                masses: vec![0.89, 0.89],
                uniform_scale: None,
            },
        )
        .unwrap()
        .value;
        let residual_frame = crate::CffGlobalPrefactorSign::from_exponent(
            residual.denominator_internal_edge_ids().len(),
        )
        .product(residual_source.source_frame)
        .factor() as f64;
        // The retained rank-one contour has source frame +1; its two
        // denominator occurrences contribute even source parity.
        assert_eq!(residual_frame, 1.0);
        let projected_value = parent_frame * projected_value;
        let residual_value = residual_frame * residual_value;
        assert!((residual_value - 1.0 / (4.0 * 0.89_f64.powi(3))).abs() < 1.0e-13);
        assert!(residual_value.abs() > 1.0e-12);
        assert!((projected_value - residual_value).abs() < 1.0e-13);
    }

    #[test]
    fn gl24_rank_four_contact_preserves_denominator_cancellation() {
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    loop_signature: [i32; 2],
                    external_signature: i32,
                    mass_key: &str| {
            ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: format!("q{edge_id}"),
                mass_key: Some(mass_key.to_string()),
                signature: MomentumSignature {
                    loop_signature: loop_signature.to_vec(),
                    external_signature: vec![external_signature],
                },
                had_pow: false,
            }
        };
        let parent = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 2, [-1, 1], -1, "m0"),
                edge(1, 0, 4, [0, -1], 0, "m1"),
                edge(2, 1, 0, [-1, 0], -1, "m0"),
                edge(3, 2, 1, [-1, 0], 0, "m0"),
                edge(4, 3, 2, [0, -1], 1, "m0"),
                edge(5, 4, 3, [0, -1], 0, "m0"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["k0".to_string(), "k1".to_string()],
            external_names: vec!["p0".to_string()],
            node_name_to_internal: (0..5).map(|node| (format!("v{node}"), node)).collect(),
        };
        let parent_generated = generate_3d_expression(
            &parent,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 4)]),
                ..Default::default()
            },
        )
        .unwrap();

        let residual = ParsedGraph {
            // Contracting edge 0 identifies parent nodes 0 and 2.
            internal_edges: vec![
                edge(0, 0, 3, [0, -1], 0, "m1"),
                edge(1, 1, 0, [-1, 0], -1, "m0"),
                edge(2, 0, 1, [-1, 0], 0, "m0"),
                edge(3, 2, 0, [0, -1], 1, "m0"),
                edge(4, 3, 2, [0, -1], 0, "m0"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: parent.loop_names.clone(),
            external_names: parent.external_names.clone(),
            node_name_to_internal: (0..4).map(|node| (format!("r{node}"), node)).collect(),
        };
        let residual_generated =
            generate_3d_expression(&residual, &Generate3DExpressionOptions::default()).unwrap();
        let bounded_residual_generated = generate_3d_expression(
            &residual,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2), (1, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let parent_input = EvaluationInput {
            external_momenta: vec![[1.3, 0.11, -0.17, 0.07]],
            loop_spatial_momenta: vec![[0.13, -0.09, 0.21], [-0.16, 0.19, 0.08]],
            masses: vec![0.0, 1.0, 0.0, 0.0, 0.0, 0.0],
            uniform_scale: None,
        };
        let residual_input = EvaluationInput {
            masses: parent_input.masses[1..].to_vec(),
            ..parent_input.clone()
        };
        let quadratic_parent_generated = generate_3d_expression(
            &parent,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let energies = residual
            .internal_edges
            .iter()
            .enumerate()
            .map(|(id, edge)| {
                let spatial = edge_spatial_momentum(
                    &edge.signature,
                    &residual_input.loop_spatial_momenta,
                    &residual_input.external_momenta,
                );
                (spatial.iter().map(|x| x * x).sum::<f64>() + residual_input.masses[id].powi(2))
                    .sqrt()
            })
            .collect::<Vec<_>>();
        let p = parent_input.external_momenta[0][0];
        let spatial = edge_spatial_momentum(
            &parent.internal_edges[0].signature,
            &parent_input.loop_spatial_momenta,
            &parent_input.external_momenta,
        );
        let spatial_squared = spatial.iter().map(|x| x * x).sum::<f64>();
        assert!((spatial_squared - 0.4025).abs() < 1.0e-15);
        // Cancelling the massless D0 once leaves the independent x and y
        // denominators with shifts [P,0] and [0,-P,0]. For n=0,1,2, sum
        // z^n/[2E_i product_{j!=i}((z+s_j)^2-E_j^2)] at z=E_i-s_i.
        // All these one-energy moments converge. Two signed Below contours
        // have positive combined orientation, so their residues multiply.
        let moments = |poles: &[(f64, f64)]| -> [f64; 3] {
            std::array::from_fn(|power| {
                poles
                    .iter()
                    .enumerate()
                    .map(|(i, &(energy, shift))| {
                        let pole = energy - shift;
                        let other_denominators = poles
                            .iter()
                            .enumerate()
                            .filter(|(j, _)| *j != i)
                            .map(|(_, &(other_energy, other_shift))| {
                                (pole + other_shift).powi(2) - other_energy.powi(2)
                            })
                            .product::<f64>();
                        pole.powi(power as i32) / (2.0 * energy * other_denominators)
                    })
                    .sum()
            })
        };
        let x = moments(&[(energies[1], p), (energies[2], 0.0)]);
        let y = moments(&[(energies[0], 0.0), (energies[3], -p), (energies[4], 0.0)]);
        let scalar_contour = x[0] * y[0];
        let quartic_contour = x[2] * y[0] + x[0] * y[2] - 2.0 * x[1] * y[1]
            + 2.0 * p * (x[1] * y[0] - x[0] * y[1])
            + (p * p - spatial_squared) * scalar_contour;
        // The quartic parent leaves D0=(Q1-Q0)^2 in the five-edge quotient.
        // Its bounded numerator must use sampled edge energies: interpolation
        // does not update the loop-energy maps used by an unbounded scalar CFF.
        let residual_numerator = "(edges[1][0]-edges[0][0])**2\
            -(edges[1][1]-edges[0][1])**2\
            -(edges[1][2]-edges[0][2])**2\
            -(edges[1][3]-edges[0][3])**2";
        let mut values = Vec::new();
        for (label, graph, generated, numerator, input, expected) in [
            (
                "quadratic parent",
                &parent,
                &quadratic_parent_generated,
                "dot(edges[0],edges[0])",
                &parent_input,
                scalar_contour,
            ),
            (
                "ordinary scalar quotient",
                &residual,
                &residual_generated,
                "1",
                &residual_input,
                scalar_contour,
            ),
            (
                "quartic parent",
                &parent,
                &parent_generated,
                "dot(edges[0],edges[0])**2",
                &parent_input,
                quartic_contour,
            ),
            (
                "bounded quadratic quotient",
                &residual,
                &bounded_residual_generated,
                residual_numerator,
                &residual_input,
                quartic_contour,
            ),
        ] {
            let actual = generated.source_conversion()
                * evaluate_expression(graph, &generated.expression, numerator, input)
                    .unwrap()
                    .value;
            let scale = actual.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
            assert!(
                (actual - expected).abs() <= 1.0e-11 * scale,
                "{label}: actual={actual:.17e}, independent contour={expected:.17e}"
            );
            values.push(actual);
        }
        for (label, parent, quotient) in [
            ("D0/D0", values[0], values[1]),
            ("D0^2/D0", values[2], values[3]),
        ] {
            let scale = parent.abs().max(quotient.abs()).max(f64::MIN_POSITIVE);
            assert!(
                (parent - quotient).abs() <= 1.0e-11 * scale,
                "{label}: parent={parent:.17e}, quotient={quotient:.17e}"
            );
        }
    }

    #[test]
    fn conservative_d5_capacity_preserves_independent_scalar_contour() {
        // This is the denominator topology of the convergent d5 ghost source.
        // Its repeated outer channel and both bubble channels can all receive
        // quadratic capacity, even when the actual numerator is constant.
        let parsed = ParsedGraph {
            internal_edges: [
                (0, 1, [1, 0], 0, "mx"),
                (0, 2, [-1, 0], 1, "ma"),
                (1, 3, [1, 0], -1, "ma"),
                (2, 3, [0, 1], 0, "mb"),
                (2, 3, [-1, -1], 1, "mc"),
            ]
            .into_iter()
            .enumerate()
            .map(|(edge_id, (tail, head, loop_signature, external, mass))| {
                ParsedGraphInternalEdge {
                    edge_id,
                    tail,
                    head,
                    label: format!("q{edge_id}"),
                    mass_key: Some(mass.to_string()),
                    signature: MomentumSignature {
                        loop_signature: loop_signature.to_vec(),
                        external_signature: vec![external],
                    },
                    had_pow: false,
                }
            })
            .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["x".to_string(), "y".to_string()],
            external_names: vec!["p".to_string()],
            node_name_to_internal: (0..4).map(|node| (format!("v{node}"), node)).collect(),
        };
        let input = EvaluationInput {
            external_momenta: vec![[1.0, 0.0, 0.0, 0.0]],
            loop_spatial_momenta: vec![[0.0; 3]; 2],
            masses: vec![2.0, 3.0, 3.0, 5.0, 7.0],
            uniform_scale: None,
        };
        let (p, ex, ea, eb, ec) = (1.0_f64, 2.0_f64, 3.0_f64, 5.0_f64, 7.0_f64);
        let s = eb + ec;
        // With dq0/(2*pi*i), the y Below contour of Dy^-1 D(p-x-y)^-1
        // is -s/[2 Eb Ec ((x-p)^2-s^2)]. The remaining x Below contour
        // supplies a second minus. Sum its simple poles at Ex and p+s,
        // and the derivative of the double pole at p+Ea independently.
        let pole = p + ea;
        let dx_at_double = pole * pole - ex * ex;
        let ds_at_double = ea * ea - s * s;
        let double_residue = (1.0 / (dx_at_double * (2.0 * ea).powi(2) * ds_at_double))
            * (-2.0 * pole / dx_at_double - 1.0 / ea - 2.0 * ea / ds_at_double);
        let simple_x =
            1.0 / (2.0 * ex * ((ex - p).powi(2) - ea * ea).powi(2) * ((ex - p).powi(2) - s * s));
        let simple_s = 1.0 / (2.0 * s * ((p + s).powi(2) - ex * ex) * (s * s - ea * ea).powi(2));
        let expected = s / (2.0 * eb * ec) * (simple_x + double_residue + simple_s);
        assert!(expected.abs() > 1.0e-8);

        for bounds in [
            Vec::new(),
            vec![(0, 1), (1, 1), (2, 1), (3, 2), (4, 1)],
            vec![(0, 1), (1, 1), (2, 1), (3, 1), (4, 2)],
            vec![(0, 1), (1, 1), (2, 1), (3, 2), (4, 2)],
        ] {
            let generated = generate_3d_expression(
                &parsed,
                &Generate3DExpressionOptions {
                    energy_degree_bounds: Some(bounds.clone()),
                    ..Default::default()
                },
            )
            .unwrap();
            let source_conversion = generated.source_conversion();
            let actual = source_conversion
                * evaluate_expression(&parsed, &generated.expression, "1", &input)
                    .unwrap()
                    .value;
            let scale = actual.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
            assert!(
                (actual - expected).abs() <= 2.0e-12 * scale,
                "bounds={bounds:?}: actual={actual:.17e}, contour={expected:.17e}",
            );
        }
    }

    #[test]
    fn independent_bubbles_bounded_maps_match_component_cff_product() {
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    loop_signature: [i32; 2],
                    external_signature: i32,
                    mass_key: &str| {
            ParsedGraphInternalEdge {
                edge_id,
                tail,
                head,
                label: format!("q{edge_id}"),
                mass_key: Some(mass_key.to_string()),
                signature: MomentumSignature {
                    loop_signature: loop_signature.to_vec(),
                    external_signature: vec![external_signature],
                },
                had_pow: false,
            }
        };
        // Incidence joins the two bubbles at node zero, while their rational
        // loop-energy rows form independent x and y components.
        let parsed = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 1, [1, 0], 0, "m0"),
                edge(1, 1, 0, [1, 0], 1, "m1"),
                edge(2, 0, 2, [0, 1], 0, "m2"),
                edge(3, 2, 0, [0, 1], -1, "m3"),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["x".to_string(), "y".to_string()],
            external_names: vec!["p".to_string()],
            node_name_to_internal: (0..3).map(|node| (format!("v{node}"), node)).collect(),
        };
        let component_local = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let cross_component = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2), (2, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let isolated_bubble =
            |loop_name: &str, external_sign: i32, masses: [&str; 2]| ParsedGraph {
                internal_edges: vec![
                    ParsedGraphInternalEdge {
                        edge_id: 0,
                        tail: 0,
                        head: 1,
                        label: "q0".to_string(),
                        mass_key: Some(masses[0].to_string()),
                        signature: MomentumSignature {
                            loop_signature: vec![1],
                            external_signature: vec![0],
                        },
                        had_pow: false,
                    },
                    ParsedGraphInternalEdge {
                        edge_id: 1,
                        tail: 1,
                        head: 0,
                        label: "q1".to_string(),
                        mass_key: Some(masses[1].to_string()),
                        signature: MomentumSignature {
                            loop_signature: vec![1],
                            external_signature: vec![external_sign],
                        },
                        had_pow: false,
                    },
                ],
                external_edges: Vec::new(),
                initial_state_cut_edges: Vec::new(),
                loop_names: vec![loop_name.to_string()],
                external_names: vec!["p".to_string()],
                node_name_to_internal: (0..2).map(|node| (format!("v{node}"), node)).collect(),
            };
        let x_bubble = isolated_bubble("x", 1, ["m0", "m1"]);
        let y_bubble = isolated_bubble("y", -1, ["m2", "m3"]);
        let x_bounded = generate_3d_expression(
            &x_bubble,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(0, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let y_scalar =
            generate_3d_expression(&y_bubble, &Generate3DExpressionOptions::default()).unwrap();
        assert!(
            component_local
                .energy_factor_components
                .iter()
                .all(|component| component.ownership
                    == crate::CffEnergyFactorOwnership::VariantLocal),
            "the component-local quadratic envelope must remain variant-local"
        );
        assert!(
            cross_component
                .energy_factor_components
                .iter()
                .all(|component| component.ownership
                    == crate::CffEnergyFactorOwnership::VariantLocal),
            "the cross-component envelope must retain variant-local bounded maps"
        );
        let x_edges = std::collections::BTreeSet::from([0, 1]);
        let y_edges = std::collections::BTreeSet::from([2, 3]);
        assert!(
            cross_component
                .expression
                .orientations
                .iter()
                .all(|orientation| {
                    orientation.variants.iter().all(|variant| {
                        let support = variant
                            .denominator_edges
                            .iter()
                            .map(|edge| edge.0)
                            .collect::<std::collections::BTreeSet<_>>();
                        !support.is_disjoint(&x_edges) && !support.is_disjoint(&y_edges)
                    })
                }),
            "a cross-component variant lost one factor of the exact component product"
        );

        let mut failures = Vec::new();
        for seed in [17, 1337, 9100] {
            let input = EvaluationInput::deterministic(
                &parsed,
                seed,
                &BTreeMap::from([
                    ("m0".to_string(), 0.43),
                    ("m1".to_string(), 0.71),
                    ("m2".to_string(), 0.59),
                    ("m3".to_string(), 0.83),
                ]),
                None,
            )
            .unwrap();
            let x_input = EvaluationInput {
                external_momenta: input.external_momenta.clone(),
                loop_spatial_momenta: vec![input.loop_spatial_momenta[0]],
                masses: input.masses[..2].to_vec(),
                uniform_scale: input.uniform_scale,
            };
            let y_input = EvaluationInput {
                external_momenta: input.external_momenta.clone(),
                loop_spatial_momenta: vec![input.loop_spatial_momenta[1]],
                masses: input.masses[2..].to_vec(),
                uniform_scale: input.uniform_scale,
            };
            // For a bubble D(q) D(q+shift), the Below poles are q=a
            // and q=b-shift. The signed contour is minus their residue sum.
            // Degrees zero through two converge and give an independent
            // product oracle for both numerators exercised below.
            let energies = parsed
                .internal_edges
                .iter()
                .enumerate()
                .map(|(id, edge)| {
                    let spatial = edge_spatial_momentum(
                        &edge.signature,
                        &input.loop_spatial_momenta,
                        &input.external_momenta,
                    );
                    (spatial.iter().map(|value| value * value).sum::<f64>()
                        + input.masses[id].powi(2))
                    .sqrt()
                })
                .collect::<Vec<_>>();
            let p = input.external_momenta[0][0];
            let moments = [
                (energies[0], energies[1], p),
                (energies[2], energies[3], -p),
            ]
            .map(|(a, b, shift)| {
                [0, 1, 2].map(|degree| {
                    -(a.powi(degree) / (2.0 * a * ((a + shift).powi(2) - b * b))
                        + (b - shift).powi(degree) / (2.0 * b * ((b - shift).powi(2) - a * a)))
                })
            });
            let component_contour = moments[0][2] * moments[1][0];
            let cross_contour = component_contour
                + 2.0 * moments[0][1] * moments[1][1]
                + moments[0][0] * moments[1][2];
            let x_raw = evaluate_expression(
                &x_bubble,
                &x_bounded.expression,
                "edges[0][0]*edges[0][0]",
                &x_input,
            )
            .unwrap()
            .value;
            let x_framed = x_raw * x_bounded.source_conversion();
            let y_raw = evaluate_expression(&y_bubble, &y_scalar.expression, "1", &y_input)
                .unwrap()
                .value;
            let y_framed = y_raw * y_scalar.source_conversion();
            let full_component_raw = evaluate_expression(
                &parsed,
                &component_local.expression,
                "edges[0][0]*edges[0][0]",
                &input,
            )
            .unwrap()
            .value;
            let full_component_framed = full_component_raw * component_local.source_conversion();
            let isolated_product = x_framed * y_framed;
            let scale = isolated_product
                .abs()
                .max(full_component_framed.abs())
                .max(f64::MIN_POSITIVE);
            if !(isolated_product.is_finite()
                && full_component_framed.is_finite()
                && (isolated_product - full_component_framed).abs() <= 1.0e-11 * scale)
            {
                failures.push(format!(
                    "isolated generated product differs from the full generated CFF at seed {seed}: isolated={isolated_product:.17e}, full={full_component_framed:.17e}, relative delta={:.17e}",
                    (isolated_product - full_component_framed).abs() / scale,
                ));
            }
            for (label, actual, expected) in [
                ("quadratic x bubble", x_framed, moments[0][2]),
                ("scalar y bubble", y_framed, moments[1][0]),
                (
                    "complete component source",
                    full_component_framed,
                    component_contour,
                ),
            ] {
                let scale = actual.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
                assert!(
                    (actual - expected).abs() <= 1.0e-11 * scale,
                    "seed {seed} {label} differs from the independent pole contour: actual={actual:.17e}, expected={expected:.17e}",
                );
            }
            let mut expanded_generated = 0.0;
            for numerator in [
                "edges[0][0]*edges[0][0]",
                "2*edges[0][0]*edges[2][0]",
                "edges[2][0]*edges[2][0]",
            ] {
                let raw =
                    evaluate_expression(&parsed, &cross_component.expression, numerator, &input)
                        .unwrap()
                        .value;
                expanded_generated += raw * cross_component.source_conversion();
            }
            let factorized_generated = evaluate_expression(
                &parsed,
                &cross_component.expression,
                "(edges[0][0]+edges[2][0])*(edges[0][0]+edges[2][0])",
                &input,
            )
            .unwrap()
            .value
                * cross_component.source_conversion();
            for (label, actual) in [
                ("expanded source", expanded_generated),
                ("factorized source", factorized_generated),
            ] {
                let scale = actual.abs().max(cross_contour.abs()).max(f64::MIN_POSITIVE);
                assert!(
                    (actual - cross_contour).abs() <= 1.0e-11 * scale,
                    "seed {seed} {label} differs from the independent quadratic product contour: actual={actual:.17e}, contour={cross_contour:.17e}",
                );
            }
            let scale = expanded_generated
                .abs()
                .max(factorized_generated.abs())
                .max(f64::MIN_POSITIVE);
            if !(expanded_generated.is_finite()
                && factorized_generated.is_finite()
                && (expanded_generated - factorized_generated).abs() <= 1.0e-11 * scale)
            {
                failures.push(format!(
                    "cross-component generated CFF changed under numerator linearity at seed {seed}: expanded={expanded_generated:.17e}, factorized={factorized_generated:.17e}, relative delta={:.17e}",
                    (expanded_generated - factorized_generated).abs() / scale,
                ));
            }
        }
        assert!(
            failures.is_empty(),
            "independent-bubble bounded maps violate their CFF product invariants:\n{}",
            failures.join("\n"),
        );
    }

    #[test]
    fn two_loop_mixed_carrier_denominator_numerator_pinches_locally() {
        let edge = |edge_id: usize,
                    tail: usize,
                    head: usize,
                    loop_signature: [i32; 2],
                    external_signature: i32| ParsedGraphInternalEdge {
            edge_id,
            tail,
            head,
            label: format!("q{edge_id}"),
            mass_key: Some("m".to_string()),
            signature: MomentumSignature {
                loop_signature: loop_signature.to_vec(),
                external_signature: vec![external_signature],
            },
            had_pow: false,
        };
        let parent = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 1, [1, 0], 0),
                edge(1, 0, 1, [-1, 1], 0),
                edge(2, 3, 0, [0, 1], 0),
                edge(3, 1, 2, [0, 1], 0),
                edge(4, 2, 3, [0, 1], -1),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["k1".to_string(), "k3".to_string()],
            external_names: vec!["p".to_string()],
            node_name_to_internal: (0..4).map(|node| (format!("v{node}"), node)).collect(),
        };
        let residual = ParsedGraph {
            internal_edges: vec![
                edge(0, 0, 0, [1, 0], 0),
                edge(1, 2, 0, [0, 1], 0),
                edge(2, 0, 1, [0, 1], 0),
                edge(3, 1, 2, [0, 1], -1),
            ],
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: parent.loop_names.clone(),
            external_names: parent.external_names.clone(),
            node_name_to_internal: (0..3).map(|node| (format!("r{node}"), node)).collect(),
        };
        let parent_generated = generate_3d_expression(
            &parent,
            &Generate3DExpressionOptions {
                energy_degree_bounds: Some(vec![(1, 2)]),
                ..Default::default()
            },
        )
        .unwrap();
        let residual_generated =
            generate_3d_expression(&residual, &Generate3DExpressionOptions::default()).unwrap();
        let parent_input = EvaluationInput {
            external_momenta: vec![[2.4, 0.0, 0.0, 0.0]],
            loop_spatial_momenta: vec![[0.31, -0.47, 0.83], [-0.19, 0.37, 0.61]],
            masses: vec![1.0; 5],
            uniform_scale: None,
        };
        let residual_input = EvaluationInput {
            masses: vec![1.0; 4],
            ..parent_input.clone()
        };
        let parent_raw = evaluate_expression(
            &parent,
            &parent_generated.expression,
            "dot(edges[1],edges[1])-1",
            &parent_input,
        )
        .unwrap()
        .value;
        let residual_raw = evaluate_expression(
            &residual,
            &residual_generated.expression,
            "1",
            &residual_input,
        )
        .unwrap()
        .value;
        // Both native expressions own their half-edge factors. Their source
        // conventions differ, so convert each complete result to the signed
        // contour J = integral dx dy/(2*pi*i)^2 before comparing them.
        let parent_frame = crate::CffGlobalPrefactorSign::from_exponent(
            parent.denominator_internal_edge_ids().len(),
        )
        .product(parent_generated.source_frame)
        .factor() as f64;
        let residual_frame = crate::CffGlobalPrefactorSign::from_exponent(
            residual.denominator_internal_edge_ids().len(),
        )
        .product(residual_generated.source_frame)
        .factor() as f64;
        let parent_value = parent_frame * parent_raw;
        let residual_value = residual_frame * residual_raw;
        let scale = parent_value
            .abs()
            .max(residual_value.abs())
            .max(f64::MIN_POSITIVE);
        assert!(
            (parent_value - residual_value).abs() <= 1.0e-12 * scale,
            "D(Q2)/D(Q2) must reproduce the contracted scalar graph: parent={parent_value:.17e} (frame={parent_frame}), residual={residual_value:.17e} (frame={residual_frame})",
        );

        // Exact cancellation leaves 1/[D(x) D(y)^2 D(y-P)]. The y=Ey
        // double pole contributes the derivative of
        // 1/[(y+Ey)^2 ((y-P)^2-Ey^2)]; the other Below pole is y=P+Ey.
        // The x tadpole contributes 1/(2Ex), with two Below signs in total.
        let [ex, ey] = [0, 1].map(|index| {
            (1.0 + parent_input.loop_spatial_momenta[index]
                .iter()
                .map(|value| value * value)
                .sum::<f64>())
            .sqrt()
        });
        let p = parent_input.external_momenta[0][0];
        let shifted_denominator = p * p - 2.0 * p * ey;
        let double_pole = -1.0 / (4.0 * ey.powi(3) * shifted_denominator)
            - (ey - p) / (2.0 * ey.powi(2) * shifted_denominator.powi(2));
        let simple_pole = 1.0 / (2.0 * ey * (p * p + 2.0 * p * ey).powi(2));
        let contour = (double_pole + simple_pole) / (2.0 * ex);
        for (label, actual) in [("parent", parent_value), ("quotient", residual_value)] {
            let scale = actual.abs().max(contour.abs()).max(f64::MIN_POSITIVE);
            assert!(
                (actual - contour).abs() <= 1.0e-12 * scale,
                "{label} differs from the independent mixed-carrier contour: actual={actual:.17e}, contour={contour:.17e}",
            );
        }
    }

    #[test]
    fn reversed_vacuum_triangle_incidence_preserves_generalized_cff() {
        let triangle = |reversed: bool| ParsedGraph {
            internal_edges: (0..3)
                .map(|edge_id| {
                    let tail = edge_id;
                    let head = (edge_id + 1) % 3;
                    ParsedGraphInternalEdge {
                        edge_id,
                        tail: if reversed { head } else { tail },
                        head: if reversed { tail } else { head },
                        label: format!("q{edge_id}"),
                        mass_key: Some("m".to_string()),
                        signature: MomentumSignature {
                            loop_signature: vec![1],
                            external_signature: Vec::new(),
                        },
                        had_pow: false,
                    }
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["q".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: (0..3).map(|node| (format!("n{node}"), node)).collect(),
        };
        let options = Generate3DExpressionOptions {
            energy_degree_bounds: Some(vec![(0, 2)]),
            ..Default::default()
        };
        let input = EvaluationInput {
            external_momenta: Vec::new(),
            loop_spatial_momenta: vec![[0.23, -0.31, 0.47]],
            masses: vec![1.0; 3],
            uniform_scale: None,
        };
        let evaluate = |parsed: &ParsedGraph| {
            let generated = generate_3d_expression(parsed, &options).unwrap();
            evaluate_expression(parsed, &generated.expression, "edges[0][0]**2", &input)
                .unwrap()
                .value
                * generated.source_frame.factor() as f64
        };
        let forward = evaluate(&triangle(false));
        let reversed = evaluate(&triangle(true));
        let scale = forward.abs().max(reversed.abs()).max(f64::MIN_POSITIVE);
        assert!(
            (forward - reversed).abs() <= 1.0e-12 * scale,
            "reversing only the source incidence of an even vacuum triangle changed its generalized CFF: forward={forward:e}, reversed={reversed:e}"
        );
    }
}

#[cfg(test)]
mod thermal_reference_tests {
    use super::*;
    use crate::{
        Generate3DExpressionOptions, MediumMode, MomentumSignature, NumeratorSamplingScaleMode,
        RepresentationMode, generate_3d_expression,
        graph_io::{
            ParsedGraphExternalEdge, ParsedGraphInitialStateCutEdge, ParsedGraphInternalEdge,
        },
        surface::LinearSurfaceKind,
    };

    impl crate::ThermalWeight {
        // Independent numeric oracle: keep this separate from symbolic to_atom.
        fn evaluate(&self, distribution: impl Fn(usize, i32, usize) -> f64) -> f64 {
            self.numerators
                .iter()
                .map(|numerator| {
                    let product = |sign| {
                        numerator
                            .positive_energies
                            .iter()
                            .map(|edge| distribution(edge.0, sign, 0))
                            .chain(
                                numerator
                                    .negative_energies
                                    .iter()
                                    .map(|edge| distribution(edge.0, -sign, 0)),
                            )
                            .product::<f64>()
                    };
                    product(1) - product(-1)
                })
                .chain(self.distributions.iter().map(|factor| {
                    distribution(factor.edge_id.0, factor.sign, factor.derivative_order)
                }))
                .product::<f64>()
        }
    }

    impl ExpressionEvaluator<'_> {
        fn scalar_variant_value(
            &self,
            variant: &crate::expression::CFFVariant,
            thermal: f64,
        ) -> Result<f64> {
            let energy_product = variant
                .half_edges
                .iter()
                .map(|edge| 2.0 * self.internal_energies[edge.0])
                .product::<f64>();
            Ok(
                variant.prefactor.to_f64() * thermal * self.tree_sum(&variant.denominator)?
                    / energy_product,
            )
        }
    }

    // Independent bosonic reference at beta=1, mu=0, expressed through coth(E/2).
    fn bose_distribution_derivative(coth: f64, sign: i32, order: usize) -> f64 {
        match order {
            0 => (f64::from(sign) + coth) / 2.0,
            1 => -(coth * coth - 1.0) / 4.0,
            2 => (coth * coth - 1.0) * coth / 4.0,
            3 => (coth * coth * (4.0 - 3.0 * coth * coth) - 1.0) / 8.0,
            _ => panic!("unexpected distribution derivative {order}"),
        }
    }

    #[test]
    fn thermal_energy_numerators_preserve_propagator_cancellation() {
        check_thermal_energy_numerator_cases(&["sunset", "double_pole"]);
    }

    #[test]
    fn thermal_triple_pole_bose_derivatives() {
        check_thermal_energy_numerator_cases(&["triple_pole"]);
    }

    fn check_thermal_energy_numerator_cases(names: &[&str]) {
        // Keep the two three-gluon vertices factorized while performing the
        // finite Lorentz contraction. The second vertex carries opposite momenta.
        let metric = [1, -1, -1, -1];
        let mut contractions = Vec::new();
        for a in 0..4 {
            for b in 0..4 {
                for c in 0..4 {
                    if a != b && a != c && b != c {
                        continue;
                    }
                    let gab = if a == b { metric[a] } else { 0 };
                    let gac = if a == c { metric[a] } else { 0 };
                    let gbc = if b == c { metric[b] } else { 0 };
                    let first = format!(
                        "{gac}*edges[0][{b}]-{gab}*edges[0][{c}]-{gbc}*edges[1][{a}]+{gab}*edges[1][{c}]+{gbc}*edges[2][{a}]-{gac}*edges[2][{b}]"
                    );
                    let second = format!(
                        "-{gac}*edges[0][{b}]+{gab}*edges[0][{c}]+{gbc}*edges[1][{a}]-{gab}*edges[1][{c}]-{gbc}*edges[2][{a}]+{gac}*edges[2][{b}]"
                    );
                    contractions.push(format!(
                        "{}*({first})*({second})",
                        metric[a] * metric[b] * metric[c]
                    ));
                }
            }
        }
        let gl1 = contractions.join("+");
        for (name, edges, signatures, bounds, input) in [
            (
                "sunset",
                vec![(0, 1), (0, 1), (0, 1)],
                vec![vec![1, 0], vec![0, 1], vec![-1, -1]],
                vec![(0, 2), (1, 2), (2, 2)],
                EvaluationInput {
                    external_momenta: Vec::new(),
                    loop_spatial_momenta: vec![
                        [2.0, 0.0, 0.0],
                        [0.75, 0.75 * 15.0_f64.sqrt(), 0.0],
                    ],
                    masses: vec![0.0; 3],
                    uniform_scale: None,
                },
            ),
            (
                "double_pole",
                vec![(0, 1), (1, 0)],
                vec![vec![1], vec![1]],
                vec![(0, 2)],
                EvaluationInput {
                    external_momenta: Vec::new(),
                    loop_spatial_momenta: vec![[0.0; 3]],
                    masses: vec![2.0; 2],
                    uniform_scale: None,
                },
            ),
            (
                "triple_pole",
                vec![(0, 1), (1, 2), (2, 0)],
                vec![vec![1], vec![1], vec![1]],
                vec![(0, 4)],
                EvaluationInput {
                    external_momenta: Vec::new(),
                    loop_spatial_momenta: vec![[0.0; 3]],
                    masses: vec![2.0; 3],
                    uniform_scale: None,
                },
            ),
        ] {
            if !names.contains(&name) {
                continue;
            }
            let n_nodes = edges.iter().flat_map(|(a, b)| [*a, *b]).max().unwrap() + 1;
            let parsed = ParsedGraph {
                loop_names: (0..signatures[0].len()).map(|i| format!("q{i}")).collect(),
                internal_edges: edges
                    .into_iter()
                    .zip(signatures)
                    .enumerate()
                    .map(
                        |(edge_id, ((tail, head), loop_signature))| ParsedGraphInternalEdge {
                            edge_id,
                            tail,
                            head,
                            label: format!("q{edge_id}"),
                            mass_key: Some(format!(
                                "m{}",
                                if name == "sunset" { edge_id } else { 0 }
                            )),
                            signature: MomentumSignature {
                                loop_signature,
                                external_signature: Vec::new(),
                            },
                            had_pow: false,
                        },
                    )
                    .collect(),
                external_edges: Vec::new(),
                initial_state_cut_edges: Vec::new(),
                external_names: Vec::new(),
                node_name_to_internal: (0..n_nodes).map(|i| (format!("v{i}"), i)).collect(),
            };
            for (representation, medium_mode, sampling_mode, uniform_scale) in itertools::iproduct!(
                [RepresentationMode::Cff, RepresentationMode::Ltd],
                [
                    MediumMode::Vacuum,
                    MediumMode::ThermodynamicEquilibrium,
                    MediumMode::ZeroTemperatureEquilibrium,
                ],
                [
                    NumeratorSamplingScaleMode::None,
                    NumeratorSamplingScaleMode::BeyondQuadratic,
                    NumeratorSamplingScaleMode::All,
                ],
                [0.75, 2.25],
            ) {
                let input = EvaluationInput {
                    uniform_scale: Some(uniform_scale),
                    ..input.clone()
                };
                let generated = generate_3d_expression(
                    &parsed,
                    &Generate3DExpressionOptions {
                        representation,
                        medium_mode,
                        energy_degree_bounds: Some(bounds.clone()),
                        numerator_sampling_scale: sampling_mode,
                        ..Default::default()
                    },
                )
                .unwrap();
                let expression = &generated.expression;
                // Keep the immutable surface/residual catalogue once. Each probe
                // still evaluates exactly one original map and variant, without
                // cloning every other residue for every scalar contribution.
                let mut branch = expression.clone();
                branch.orientations.clear();
                let uses_uniform_scale = (representation == RepresentationMode::Cff
                    || !crate::graph_io::repeated_groups(&parsed).is_empty())
                    && bounds
                        .iter()
                        .any(|(_, degree)| sampling_mode.is_active_for_degree(*degree));
                assert_eq!(
                    expression
                        .orientations
                        .iter()
                        .flat_map(|orientation| &orientation.edge_energy_map)
                        .any(LinearEnergyExpr::uses_uniform_scale),
                    uses_uniform_scale,
                    "{name}, {representation:?}, {medium_mode:?}, {sampling_mode:?}: numerator sampling nodes"
                );
                assert_eq!(
                    expression
                        .orientations
                        .iter()
                        .flat_map(|orientation| &orientation.variants)
                        .any(|variant| variant.uniform_scale_power != 0),
                    uses_uniform_scale,
                    "{name}, {representation:?}, {medium_mode:?}, {sampling_mode:?}: compensating M powers"
                );
                let evaluator = ExpressionEvaluator::new(&parsed, expression, &input);
                let energies = &evaluator.internal_energies;
                let source_conversion = generated.source_conversion();
                // Keep one surface catalogue while selecting individual terms.
                // Cloning the whole representation for every variant makes this
                // oracle quadratic in the generated representation size.
                let mut branch = expression.clone();
                branch.orientations.clear();
                for vacuum_limit in [true, false] {
                    if !vacuum_limit && medium_mode != MediumMode::ThermodynamicEquilibrium {
                        continue;
                    }
                    let coth = energies
                        .iter()
                        .map(|energy| {
                            if vacuum_limit {
                                1.0
                            } else {
                                1.0 / (energy / 2.0).tanh()
                            }
                        })
                        .collect::<Vec<_>>();
                    let tadpoles = energies
                        .iter()
                        .zip(&coth)
                        .map(|(e, c)| c / (2.0 * e))
                        .collect::<Vec<_>>();
                    let mut cases = Vec::new();
                    if name == "sunset" {
                        // Independent bosonic Matsubara sunset formula; the raw
                        // contour convention contributes its overall minus sign.
                        let scalar = -(0..8)
                            .map(|bits| {
                                let signs = [0, 1, 2]
                                    .map(|i| if bits & (1 << i) == 0 { -1.0 } else { 1.0 });
                                let weight = [1.0, -1.0].map(|s| {
                                    (0..3)
                                        .map(|i| (coth[i] + s * signs[i]) / 2.0)
                                        .product::<f64>()
                                });
                                (weight[0] - weight[1])
                                    / (0..3).map(|i| signs[i] * energies[i]).sum::<f64>()
                            })
                            .sum::<f64>()
                            / energies.iter().map(|e| 2.0 * e).product::<f64>();
                        cases.push(("1".to_string(), scalar));
                        for (i, energy) in energies.iter().enumerate() {
                            // qi0^2 = Di + Ei^2 leaves the product of the other
                            // two tadpoles when its own propagator cancels.
                            let contact = (0..3)
                                .filter(|j| *j != i)
                                .map(|j| tadpoles[j])
                                .product::<f64>();
                            cases.push((
                                format!("edges[{i}][0]**2"),
                                contact + energy.powi(2) * scalar,
                            ));
                        }
                        // Momentum conservation gives N_GL1=-9 sum qi^2.
                        // For massless lines each qi^2 cancels its propagator.
                        cases.push((
                            gl1.clone(),
                            -9.0 * (0..3)
                                .map(|i| tadpoles[i] * tadpoles[(i + 1) % 3])
                                .sum::<f64>(),
                        ));
                    } else {
                        let e = energies[0];
                        let c = coth[0];
                        // Jr = T sum_n (omega_n^2+E^2)^(-r), obtained from
                        // J1=coth(E/2)/(2E) by differentiation with respect to E^2.
                        let j1 = tadpoles[0];
                        let j2 = c / (4.0 * e.powi(3)) + (c * c - 1.0) / (8.0 * e.powi(2));
                        let j3 = 3.0 * c / (16.0 * e.powi(5))
                            + 3.0 * (c * c - 1.0) / (32.0 * e.powi(4))
                            + c * (c * c - 1.0) / (32.0 * e.powi(3));
                        if name == "double_pole" {
                            cases.push(("1".to_string(), j2));
                            cases.push(("edges[0][0]**2".to_string(), -(j1 - e * e * j2)));
                        } else {
                            cases.push(("1".to_string(), -j3));
                            cases.push((
                                "edges[0][0]**4".to_string(),
                                -(j1 - 2.0 * e * e * j2 + e.powi(4) * j3),
                            ));
                        }
                    }
                    let distribution = |edge: usize, sign: i32, order| {
                        bose_distribution_derivative(coth[edge], sign, order)
                    };
                    for (numerator, expected) in cases {
                        let numerator_expr = NumeratorExpr::parse(&numerator).unwrap();
                        let mut actual = 0.0;
                        for orientation in &expression.orientations {
                            branch.orientations = vec![orientation.clone()].into();
                            branch.orientations[OrientationID(0)].variants.clear();
                            for variant in &orientation.variants {
                                let thermal = variant.thermal_weight.evaluate(distribution);
                                // Reuse the full evaluator for every variant, including
                                // numerator surfaces, maps and variant-local half edges.
                                branch.orientations[OrientationID(0)].variants.clear();
                                branch.orientations[OrientationID(0)]
                                    .variants
                                    .push(variant.clone());
                                actual += thermal
                                    * ExpressionEvaluator::new(&parsed, &branch, &input)
                                        .evaluate(&numerator_expr)
                                        .unwrap()
                                        .value;
                            }
                        }
                        actual *= source_conversion;
                        let scale = actual.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
                        assert!(
                            (actual - expected).abs() <= 2.0e-10 * scale,
                            "{name}, {representation:?}, {medium_mode:?}, {sampling_mode:?}, M={uniform_scale}, vacuum_limit={vacuum_limit}, numerator={numerator}: actual={actual:.17e}, exact={expected:.17e}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn thermal_self_energy_insertion_is_finite_with_two_and_four_external_legs() {
        for external_leg_count in [2, 4] {
            let external_count = external_leg_count - 1;
            let parsed = ParsedGraph {
                // The two serial lines carry k, while the insertion carries
                // l and k-l. The other bubble line carries k-p.
                internal_edges: [
                    (0, 1, vec![1, 0]),
                    (1, 2, vec![0, 1]),
                    (1, 2, vec![1, -1]),
                    (2, 3, vec![1, 0]),
                    (3, 0, vec![1, 0]),
                ]
                .into_iter()
                .enumerate()
                .map(
                    |(edge_id, (tail, head, loop_signature))| ParsedGraphInternalEdge {
                        edge_id,
                        tail,
                        head,
                        label: format!("q{edge_id}"),
                        mass_key: Some("m".to_string()),
                        signature: MomentumSignature {
                            loop_signature,
                            external_signature: (0..external_count)
                                .map(|external_id| -i32::from(edge_id == 4 && external_id < 2))
                                .collect(),
                        },
                        had_pow: false,
                    },
                )
                .collect(),
                // With four legs, p1+p2 enters vertex 0 and p3 and
                // -(p1+p2+p3) enter vertex 3. No external leg is zero.
                external_edges: (0..external_leg_count)
                    .map(|external_id| {
                        let outgoing = external_id == external_count;
                        let node = if external_id < external_leg_count / 2 {
                            0
                        } else {
                            3
                        };
                        ParsedGraphExternalEdge {
                            edge_id: 10_000_000 + external_id,
                            source: outgoing.then_some(node),
                            destination: (!outgoing).then_some(node),
                            label: format!("p{external_id}"),
                            external_coefficients: (0..external_count)
                                .map(|index| {
                                    if outgoing {
                                        -1
                                    } else {
                                        i32::from(index == external_id)
                                    }
                                })
                                .collect(),
                        }
                    })
                    .collect(),
                initial_state_cut_edges: Vec::new(),
                loop_names: vec!["k".to_string(), "l".to_string()],
                external_names: (0..external_count)
                    .map(|index| format!("p{index}"))
                    .collect(),
                node_name_to_internal: (0..4).map(|node| (format!("v{node}"), node)).collect(),
            };
            let generated = generate_3d_expression(
                &parsed,
                &Generate3DExpressionOptions {
                    medium_mode: MediumMode::ThermodynamicEquilibrium,
                    ..Default::default()
                },
            )
            .unwrap();
            let expression = &generated.expression;
            assert_eq!(expression.orientations.len(), 32);
            for external_energy in [0.0, 0.17] {
                let input = EvaluationInput {
                    external_momenta: if external_leg_count == 2 {
                        vec![[external_energy, 0.4, -0.2, 0.6]]
                    } else {
                        vec![
                            [external_energy / 3.0, 0.1, -0.3, 0.2],
                            [2.0 * external_energy / 3.0, 0.3, 0.1, 0.4],
                            [0.2, -0.1, 0.2, -0.4],
                        ]
                    },
                    loop_spatial_momenta: vec![[1.1, -0.7, 0.9], [-0.3, 0.8, 0.4]],
                    masses: vec![0.5; 5],
                    uniform_scale: None,
                };
                let evaluator = ExpressionEvaluator::new(&parsed, expression, &input);
                let distribution = |edge: usize, sign, order| {
                    let coth = 1.0 / (evaluator.internal_energies[edge] / 2.0).tanh();
                    bose_distribution_derivative(coth, sign, order)
                };
                let mut result = 0.0;
                for (orientation_id, orientation) in expression.orientations.iter().enumerate() {
                    assert!(
                        !orientation.variants.is_empty(),
                        "{external_leg_count} external legs: dropped orientation {orientation_id}"
                    );
                    for variant in &orientation.variants {
                        let thermal = variant.thermal_weight.evaluate(distribution);
                        let value = evaluator.scalar_variant_value(variant, thermal).unwrap();
                        assert!(
                            value.is_finite(),
                            "{external_leg_count} external legs, p0={external_energy}: nonfinite orientation {orientation_id}"
                        );
                        result += value;
                    }
                }
                result *= generated.source_frame.factor() as f64;
                assert!(result.is_finite() && result != 0.0);
                if external_energy == 0.0 {
                    // Independent beta=1 bosonic Matsubara sum:
                    // sum_(n,m) [(wn²+A²)² (wm²+C²)
                    //             ((wn-wm)²+D²) (wn²+B²)]^-1.
                    // Sum m analytically, with c=coth(C/2), d=coth(D/2):
                    // [(c+d)(C+D)/(wn²+(C+D)²)
                    //  +(d-c)(C-D)/(wn²+(C-D)²)]/(4CD).
                    // The remaining sum at 60 decimal digits agrees beyond
                    // 25 digits between |n| <= 1000 and |n| <= 10000.
                    let expected = 0.022_786_301_951_074_275;
                    assert!(
                        (result - expected).abs() < 5.0e-12 * expected,
                        "{external_leg_count} external legs: {result:.17e} != {expected:.17e}"
                    );
                }
            }
        }
    }

    #[test]
    fn embedded_mixed_coordinate_terminal_keeps_ambient_below_poles() {
        use linnet::half_edge::involution::{EdgeIndex, Orientation};

        let parsed = ParsedGraph {
            internal_edges: [vec![1, 1], vec![1, 0]]
                .into_iter()
                .enumerate()
                .map(|(edge_id, loop_signature)| ParsedGraphInternalEdge {
                    edge_id,
                    tail: 0,
                    head: 0,
                    label: format!("q{edge_id}"),
                    mass_key: Some(format!("m{edge_id}")),
                    signature: MomentumSignature {
                        loop_signature,
                        external_signature: Vec::new(),
                    },
                    had_pow: false,
                })
                .collect(),
            external_edges: Vec::new(),
            initial_state_cut_edges: Vec::new(),
            loop_names: vec!["k".to_string(), "l".to_string()],
            external_names: Vec::new(),
            node_name_to_internal: BTreeMap::from([("v0".to_string(), 0)]),
        };
        assert!(crate::validate_parsed_graph(&parsed).ok);
        let generated = generate_3d_expression(
            &parsed,
            &Generate3DExpressionOptions {
                cff_generation_context: crate::CffGenerationContext::EmbeddedCffFactor,
                energy_degree_bounds: Some(vec![(0, 1), (1, 1)]),
                ..Default::default()
            },
        )
        .unwrap();
        let input = EvaluationInput {
            external_momenta: Vec::new(),
            loop_spatial_momenta: vec![[0.21, -0.32, 0.17], [-0.27, 0.19, 0.41]],
            masses: vec![0.73, 1.1],
            uniform_scale: None,
        };
        let evaluator = ExpressionEvaluator::new(&parsed, &generated.expression, &input);
        let [a, b] = [
            evaluator.internal_energies[0],
            evaluator.internal_energies[1],
        ];
        // q0=k+l, q1=k: the existing ordered ambient (Below, Below)
        // residue prescription selects (q0,q1)=(+a,-b), with coefficient
        // +1/(4ab). Independent Below choices in q coordinates select a
        // different odd functional even though its scalar value agrees.
        assert_eq!(generated.expression.orientations.len(), 1);
        let orientation = &generated.expression.orientations[OrientationID(0)];
        assert_eq!(
            orientation.data.orientation[EdgeIndex(0)],
            Orientation::Default
        );
        assert_eq!(
            orientation.data.orientation[EdgeIndex(1)],
            Orientation::Reversed
        );
        let source_frame = crate::CffGlobalPrefactorSign::from_exponent(2)
            .product(generated.source_frame)
            .factor() as f64;
        for (numerator, expected) in [
            ("1", 1.0 / (4.0 * a * b)),
            ("edges[0][0]", 1.0 / (4.0 * b)),
            ("edges[1][0]", -1.0 / (4.0 * a)),
            ("loops[0][0]", -1.0 / (4.0 * a)),
            ("loops[1][0]", (a + b) / (4.0 * a * b)),
            ("edges[0][0]*edges[1][0]", -0.25),
        ] {
            let actual = source_frame
                * evaluator
                    .evaluate(&NumeratorExpr::parse(numerator).unwrap())
                    .unwrap()
                    .value;
            assert!(
                (actual - expected).abs() <= 1.0e-12 * expected.abs(),
                "{numerator}: ambient Below residue {actual:.17e} != {expected:.17e}"
            );
        }
    }

    #[test]
    fn free_tadpoles_and_inherited_contacts_match_contour_oracles() {
        use linnet::half_edge::involution::{EdgeIndex, Orientation};

        for (name, edges, factors, cancelled) in [
            (
                "standalone_tadpole",
                vec![(0, 0, 0, 0, 0.73)],
                vec![vec![0]],
                false,
            ),
            (
                "shifted_standalone_tadpole",
                vec![(0, 0, 0, 1, 0.73)],
                vec![vec![0]],
                false,
            ),
            (
                "tadpole_at_first_bubble_vertex",
                vec![(0, 0, 0, 0, 0.73), (0, 1, 1, 0, 0.9), (1, 0, 1, 0, 1.2)],
                vec![vec![0], vec![1, 2]],
                false,
            ),
            (
                "tadpole_at_second_bubble_vertex",
                vec![(1, 1, 0, 0, 0.73), (0, 1, 1, 0, 0.9), (1, 0, 1, 0, 1.2)],
                vec![vec![0], vec![1, 2]],
                false,
            ),
            (
                "shifted_tadpole_at_second_bubble_vertex",
                vec![(1, 1, 0, -1, 0.73), (0, 1, 1, 0, 0.9), (1, 0, 1, 0, 1.2)],
                vec![vec![0], vec![1, 2]],
                false,
            ),
            (
                "disconnected_tadpoles",
                vec![(0, 0, 0, 0, 0.73), (1, 1, 1, 0, 1.1)],
                vec![vec![0], vec![1]],
                false,
            ),
            (
                "disconnected_bubbles",
                vec![
                    (0, 1, 0, 0, 0.73),
                    (1, 0, 0, 1, 0.9),
                    (2, 3, 1, 0, 1.1),
                    (3, 2, 1, -1, 1.2),
                ],
                vec![vec![0, 1], vec![2, 3]],
                false,
            ),
            (
                "charged_bubble",
                vec![(0, 1, 0, 0, 0.73), (1, 0, 0, 1, 0.9)],
                vec![vec![0, 1]],
                false,
            ),
            (
                "inherited_bubble_contact",
                vec![(0, 1, 0, 0, 0.73), (1, 0, 0, 1, 0.9)],
                vec![vec![1]],
                true,
            ),
            (
                "cancelled_triangle_leaves_convergent_bubble",
                vec![(0, 1, 0, 0, 0.73), (1, 2, 0, 1, 0.9), (2, 0, 0, -1, 1.2)],
                vec![vec![1, 2]],
                true,
            ),
        ] {
            let inherited_contact = cancelled && factors[0].len() == 1;
            let numerator_edge = usize::from(inherited_contact);
            let node_count = edges
                .iter()
                .flat_map(|edge| [edge.0, edge.1])
                .max()
                .unwrap()
                + 1;
            let loop_count = edges.iter().map(|edge| edge.2).max().unwrap() + 1;
            let has_external = edges.iter().any(|edge| edge.3 != 0);
            let parsed = ParsedGraph {
                internal_edges: edges
                    .iter()
                    .enumerate()
                    .map(
                        |(edge_id, &(tail, head, loop_id, shift, _))| ParsedGraphInternalEdge {
                            edge_id,
                            tail,
                            head,
                            label: format!("q{edge_id}"),
                            mass_key: Some(format!("m{edge_id}")),
                            signature: MomentumSignature {
                                loop_signature: (0..loop_count)
                                    .map(|index| i32::from(index == loop_id))
                                    .collect(),
                                external_signature: if has_external {
                                    vec![shift]
                                } else {
                                    Vec::new()
                                },
                            },
                            had_pow: false,
                        },
                    )
                    .collect(),
                external_edges: (0..node_count)
                    .filter_map(|node| {
                        let coefficient: i32 = edges
                            .iter()
                            .map(|edge| {
                                edge.3 * (i32::from(edge.0 == node) - i32::from(edge.1 == node))
                            })
                            .sum();
                        (coefficient != 0).then(|| ParsedGraphExternalEdge {
                            edge_id: 10_000_000 + node,
                            source: None,
                            destination: Some(node),
                            label: format!("p{node}"),
                            external_coefficients: vec![coefficient],
                        })
                    })
                    .collect(),
                initial_state_cut_edges: Vec::new(),
                loop_names: (0..loop_count).map(|index| format!("k{index}")).collect(),
                external_names: if has_external {
                    vec!["p".to_string()]
                } else {
                    Vec::new()
                },
                node_name_to_internal: (0..node_count)
                    .map(|node| (format!("v{node}"), node))
                    .collect(),
            };
            let validation = crate::validate_parsed_graph(&parsed);
            assert!(validation.ok);
            assert!(validation.vertex_external_balance_info.is_empty());
            let input = EvaluationInput {
                external_momenta: if has_external {
                    vec![[0.37, 0.07, -0.11, 0.23]]
                } else {
                    Vec::new()
                },
                loop_spatial_momenta: [[0.21, -0.32, 0.17], [-0.27, 0.19, 0.41]][..loop_count]
                    .to_vec(),
                masses: edges.iter().map(|edge| edge.4).collect(),
                uniform_scale: None,
            };
            for (representation, medium_mode) in itertools::iproduct!(
                [RepresentationMode::Cff, RepresentationMode::Ltd],
                [
                    MediumMode::Vacuum,
                    MediumMode::ThermodynamicEquilibrium,
                    MediumMode::ZeroTemperatureEquilibrium,
                ]
            ) {
                for (bound, sampling_mode, uniform_scale) in [
                    (None, NumeratorSamplingScaleMode::None, None),
                    (Some(2), NumeratorSamplingScaleMode::None, None),
                    (Some(3), NumeratorSamplingScaleMode::None, None),
                    (Some(1), NumeratorSamplingScaleMode::All, Some(0.91)),
                    (Some(1), NumeratorSamplingScaleMode::All, Some(1.37)),
                    (Some(2), NumeratorSamplingScaleMode::All, Some(0.91)),
                    (Some(2), NumeratorSamplingScaleMode::All, Some(1.37)),
                    (
                        Some(3),
                        NumeratorSamplingScaleMode::BeyondQuadratic,
                        Some(0.91),
                    ),
                    (
                        Some(3),
                        NumeratorSamplingScaleMode::BeyondQuadratic,
                        Some(1.37),
                    ),
                ] {
                    // Free tadpoles support uniform interpolation through degree
                    // two. Keep cubic free terminals and quartic triangle contacts
                    // outside this normalization check.
                    if (cancelled && bound != Some(2))
                        || (cancelled
                            && !inherited_contact
                            && sampling_mode != NumeratorSamplingScaleMode::None)
                        || (factors[0].len() == 1 && bound == Some(3))
                    {
                        continue;
                    }
                    let input = EvaluationInput {
                        uniform_scale,
                        ..input.clone()
                    };
                    let generated = generate_3d_expression(
                        &parsed,
                        &Generate3DExpressionOptions {
                            representation,
                            medium_mode,
                            energy_degree_bounds: bound.map(|degree| {
                                if inherited_contact {
                                    vec![(0, 2), (1, 1)]
                                } else if name == "disconnected_tadpoles" {
                                    vec![(0, degree), (1, degree)]
                                } else {
                                    vec![(0, if cancelled { 4 } else { degree })]
                                }
                            }),
                            numerator_sampling_scale: sampling_mode,
                            ..Default::default()
                        },
                    )
                    .unwrap_or_else(|error| {
                        panic!(
                            "{name}, {representation:?}, {medium_mode:?}, bound={bound:?}, {sampling_mode:?}, M={uniform_scale:?}: {error}"
                        )
                    });
                    let expression = &generated.expression;
                    // Keep the immutable surface/residual catalogue once. Each probe
                    // still evaluates exactly one original map and variant, without
                    // cloning every other residue for every scalar contribution.
                    let mut branch = expression.clone();
                    branch.orientations.clear();
                    let evaluator = ExpressionEvaluator::new(&parsed, expression, &input);
                    let energies = &evaluator.internal_energies;
                    let source_conversion = generated.source_conversion();
                    for (fermion, mu, vacuum_limit) in [
                        (false, 0.0, true),
                        (false, 0.0, false),
                        (false, 0.21, false),
                        (false, -0.21, false),
                        (true, 0.0, false),
                        (true, 0.21, false),
                        (true, -0.21, false),
                        (true, 1.3, false),
                        (true, -1.3, false),
                        (true, 0.21, true),
                        (true, -0.21, true),
                    ] {
                        if (medium_mode == MediumMode::Vacuum && !vacuum_limit)
                            || (cancelled && !inherited_contact && (fermion || mu != 0.0))
                        {
                            continue;
                        }
                        let zero_temperature =
                            vacuum_limit || medium_mode != MediumMode::ThermodynamicEquilibrium;
                        // Only the numerator edge is charged. Any spectator bubble
                        // is bosonic. At beta=1.4, h=1+2n_B or 1-2n_F.
                        let hyperbolic = |edge: usize, orientation: i32| {
                            let charged =
                                (!cancelled || inherited_contact) && edge == numerator_edge;
                            let shifted = energies[edge]
                                - if charged {
                                    f64::from(orientation) * mu
                                } else {
                                    0.0
                                };
                            if vacuum_limit {
                                1.0
                            } else if zero_temperature {
                                shifted.signum()
                            } else if charged && fermion {
                                (0.7 * shifted).tanh()
                            } else {
                                1.0 / (0.7 * shifted).tanh()
                            }
                        };
                        // A quadratic tadpole numerator includes the formal zero-edge
                        // contact q0^2/D = 1 + E^2/D. Check constant and linear pole
                        // moments under each bound, including uniform interpolation
                        // whose sample signs differ from the retained thermal poles.
                        // The cancelled triangle leaves a convergent bubble through
                        // degree two.
                        let max_degree = if bound.is_none() {
                            0
                        } else if cancelled && !inherited_contact {
                            2
                        } else {
                            1
                        };
                        for (degree, loop_numerator) in
                            itertools::iproduct!(0..=max_degree, [false, true])
                        {
                            if (loop_numerator && (edges[numerator_edge].3 == 0 || degree == 0))
                                || (representation == RepresentationMode::Ltd
                                    && !inherited_contact
                                    && factors[0].len() == 1
                                    && degree != 0)
                            {
                                // A free odd tadpole uses a symmetric CFF contour,
                                // unlike the directed vacuum LTD prescription.
                                continue;
                            }
                            let moment = if loop_numerator {
                                format!("loops[0][0]**{degree}")
                            } else {
                                format!("edges[{numerator_edge}][0]**{degree}")
                            };
                            let numerator = if cancelled {
                                // D0 cancels exactly. A retained one-line contact follows
                                // its parent's Below prescription; it is not a new free
                                // tadpole. The retained triangle quotient converges.
                                format!("(dot(edges[0],edges[0])-0.73**2)*({moment})")
                            } else {
                                moment
                            };
                            let numerator_expr = NumeratorExpr::parse(&numerator).unwrap();
                            let mut actual = 0.0;
                            for orientation in &expression.orientations {
                                branch.orientations = vec![orientation.clone()].into();
                                branch.orientations[OrientationID(0)].variants.clear();
                                let distribution = |edge: usize, sign: i32, order| {
                                    assert_eq!(
                                        order, 0,
                                        "{name}: distinct simple poles need no distribution derivatives"
                                    );
                                    let pole_sign = match orientation.data.orientation
                                        [EdgeIndex(edge)]
                                    {
                                        Orientation::Default => 1,
                                        Orientation::Reversed => -1,
                                        Orientation::Undirected => {
                                            panic!(
                                                "{name}, {representation:?}, {medium_mode:?}, bound={bound:?}, {sampling_mode:?}, M={uniform_scale:?}: unoriented thermal pole on edge {edge}"
                                            )
                                        }
                                    };
                                    (f64::from(sign) + hyperbolic(edge, pole_sign)) / 2.0
                                };
                                for variant in &orientation.variants {
                                    let thermal = variant.thermal_weight.evaluate(distribution);
                                    branch.orientations[OrientationID(0)].variants.clear();
                                    branch.orientations[OrientationID(0)]
                                        .variants
                                        .push(variant.clone());
                                    let term = thermal
                                        * ExpressionEvaluator::new(&parsed, &branch, &input)
                                            .evaluate(&numerator_expr)
                                            .unwrap()
                                            .value;
                                    assert!(
                                        term.is_finite(),
                                        "{name}, {representation:?}, {medium_mode:?}, numerator={numerator}"
                                    );
                                    actual += term;
                                }
                            }
                            actual *= source_conversion;
                            let expected = factors
                                .iter()
                                .enumerate()
                                .map(|(factor, edge_ids)| {
                                    let mut contour = 0.0;
                                    for &edge in edge_ids {
                                        for sign in [-1, 1] {
                                            let pole = f64::from(sign) * energies[edge]
                                                - f64::from(edges[edge].3) * 0.37;
                                            let weight =
                                                if edge_ids.len() == 1 && !inherited_contact {
                                                    hyperbolic(edge, sign) / 2.0
                                                } else if medium_mode == MediumMode::Vacuum {
                                                    if sign == 1 { 1.0 } else { 0.0 }
                                                } else {
                                                    (f64::from(sign) + hyperbolic(edge, sign)) / 2.0
                                                };
                                            let other_denominators = edge_ids
                                                .iter()
                                                .filter(|&&other| other != edge)
                                                .map(|&other| {
                                                    (pole + f64::from(edges[other].3) * 0.37)
                                                        .powi(2)
                                                        - energies[other].powi(2)
                                                })
                                                .product::<f64>();
                                            // q=k+shift: the loop pole is sE-shift,
                                            // while the charged edge remains on shell at sE.
                                            let numerator_energy = if loop_numerator {
                                                pole
                                            } else {
                                                f64::from(sign) * energies[edge]
                                                    + f64::from(
                                                        edges[numerator_edge].3 - edges[edge].3,
                                                    ) * 0.37
                                            };
                                            let moment = if factor == 0 {
                                                numerator_energy.powi(degree)
                                            } else {
                                                1.0
                                            };
                                            contour -= weight * moment
                                                / (2.0 * energies[edge] * other_denominators);
                                        }
                                    }
                                    contour
                                })
                                .product::<f64>();
                            // Zero odd moments need an absolute rounding allowance on
                            // the same physical scale as the even tadpole moments.
                            let scale = actual.abs().max(expected.abs()).max(1.0);
                            assert!(
                                (actual - expected).abs() <= 2.0e-11 * scale,
                                "{name}, {representation:?}, {medium_mode:?}, bound={bound:?}, {sampling_mode:?}, M={uniform_scale:?}, fermion={fermion}, mu={mu}, vacuum_limit={vacuum_limit}, numerator={numerator}: actual={actual:.17e}, contour={expected:.17e}"
                            );
                            if inherited_contact && vacuum_limit && degree == 1 {
                                // Literal inherited Below residue: -N(E1)/(2E1).
                                // Free-tadpole averaging would erase the edge moment.
                                let selected = if loop_numerator {
                                    -(energies[1] - 0.37) / (2.0 * energies[1])
                                } else {
                                    -0.5
                                };
                                assert!(
                                    (actual - selected).abs() <= 2.0e-11,
                                    "{medium_mode:?}: inherited odd contact must retain its selected pole: {actual:.17e} != {selected:.17e}"
                                );
                            }
                            if !cancelled && factors[0].len() == 1 && degree == 1 && mu == 0.0 {
                                if loop_numerator {
                                    assert!(
                                        expected.abs() > 1.0e-4,
                                        "the affine shift leaves a nonzero odd loop moment"
                                    );
                                } else {
                                    assert_eq!(
                                        expected, 0.0,
                                        "symmetric odd edge-energy tadpole moment"
                                    );
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn connected_scalar_graphs_match_independent_contour_products() {
        for (name, edges, components, cut) in [
            (
                "triangle_bubble",
                vec![
                    (0, 1, 0, 0, 0.8),
                    (1, 2, 0, 1, 1.1),
                    (2, 0, 0, -1, 1.3),
                    (0, 3, 1, 0, 0.9),
                    (3, 0, 1, 1, 1.2),
                ],
                vec![vec![0, 1, 2], vec![3, 4]],
                None,
            ),
            (
                "tadpole_bubble",
                vec![(0, 0, 0, 0, 0.73), (0, 1, 1, 0, 0.9), (1, 0, 1, 1, 1.2)],
                vec![vec![0], vec![1, 2]],
                None,
            ),
            (
                "two_tadpoles",
                vec![(0, 0, 0, 0, 0.73), (0, 0, 1, 0, 1.1)],
                vec![vec![0], vec![1]],
                None,
            ),
            (
                "bubble_two_tadpoles",
                vec![
                    (0, 1, 0, 0, 0.9),
                    (1, 0, 0, 1, 1.2),
                    (0, 0, 1, 0, 0.73),
                    (1, 1, 2, 0, 1.1),
                ],
                vec![vec![0, 1], vec![2], vec![3]],
                None,
            ),
            (
                "cut_bubble_with_uncut_shifted_bubble_at_first_vertex",
                vec![
                    (0, 1, 0, 0, 0.8),
                    (1, 0, 0, 1, 1.1),
                    (0, 2, 1, 0, 0.9),
                    (2, 0, 1, 1, 1.2),
                ],
                vec![vec![0, 1], vec![2, 3]],
                Some((0, 1)),
            ),
            (
                "cut_bubble_with_uncut_shifted_bubble_at_second_vertex",
                vec![
                    (0, 1, 0, 0, 0.8),
                    (1, 0, 0, 1, 1.1),
                    (1, 2, 1, 0, 0.9),
                    (2, 1, 1, 1, 1.2),
                ],
                vec![vec![0, 1], vec![2, 3]],
                Some((0, 1)),
            ),
        ] {
            for medium_mode in [MediumMode::Vacuum, MediumMode::ThermodynamicEquilibrium] {
                for generic_spatial_momenta in [false, true] {
                    let mut values = Vec::new();
                    for (part, edge_ids) in std::iter::once((0..edges.len()).collect::<Vec<_>>())
                        .chain(components.clone())
                        .enumerate()
                    {
                        let nodes = edge_ids
                            .iter()
                            .flat_map(|&edge_id| [edges[edge_id].0, edges[edge_id].1])
                            .collect::<std::collections::BTreeSet<_>>()
                            .into_iter()
                            .enumerate()
                            .map(|(local, original)| (original, local))
                            .collect::<BTreeMap<_, _>>();
                        let loops = edge_ids
                            .iter()
                            .map(|&edge_id| edges[edge_id].2)
                            .collect::<std::collections::BTreeSet<_>>()
                            .into_iter()
                            .collect::<Vec<_>>();
                        let has_external = edge_ids.iter().any(|&edge_id| edges[edge_id].3 != 0);
                        let local_cut = cut.filter(|(tail, head)| {
                            nodes.contains_key(tail) && nodes.contains_key(head)
                        });
                        let mut parsed = ParsedGraph {
                            internal_edges: edge_ids
                                .iter()
                                .enumerate()
                                .map(|(edge_id, &original)| {
                                    let (tail, head, loop_id, shift, _) = edges[original];
                                    ParsedGraphInternalEdge {
                                        edge_id,
                                        tail: nodes[&tail],
                                        head: nodes[&head],
                                        label: format!("q{original}"),
                                        mass_key: Some(format!("m{original}")),
                                        signature: MomentumSignature {
                                            loop_signature: loops
                                                .iter()
                                                .map(|&index| i32::from(index == loop_id))
                                                .collect(),
                                            external_signature: if has_external {
                                                vec![shift]
                                            } else {
                                                Vec::new()
                                            },
                                        },
                                        had_pow: false,
                                    }
                                })
                                .collect(),
                            // Supply the actual affine boundary of each graph.
                            // The intact triangle+bubble has injections p,-2p,p
                            // at vertices 1,2,3, with none at the articulation.
                            external_edges: nodes
                                .iter()
                                .filter_map(|(&original, &node)| {
                                    let mut coefficient: i32 = edge_ids
                                        .iter()
                                        .map(|&edge_id| {
                                            let (tail, head, _, shift, _) = edges[edge_id];
                                            (i32::from(tail == original)
                                                - i32::from(head == original))
                                                * shift
                                        })
                                        .sum();
                                    if let Some((tail, head)) = local_cut {
                                        coefficient += i32::from(tail == original)
                                            - i32::from(head == original);
                                    }
                                    (coefficient != 0).then(|| ParsedGraphExternalEdge {
                                        edge_id: 10_000_000 + node,
                                        source: (coefficient < 0).then_some(node),
                                        destination: (coefficient > 0).then_some(node),
                                        label: format!("p{node}"),
                                        external_coefficients: vec![coefficient],
                                    })
                                })
                                .collect(),
                            initial_state_cut_edges: Vec::new(),
                            loop_names: loops.iter().map(|index| format!("k{index}")).collect(),
                            external_names: if has_external {
                                vec!["p".to_string()]
                            } else {
                                Vec::new()
                            },
                            node_name_to_internal: nodes
                                .values()
                                .map(|&node| (format!("v{node}"), node))
                                .collect(),
                        };
                        if let Some((tail, head)) = local_cut {
                            // The first bubble's cut replaces its ordinary
                            // boundary legs; the second bubble still carries
                            // the same p through its own external attachments.
                            let edge_id = parsed.internal_edges.len();
                            parsed.internal_edges.push(ParsedGraphInternalEdge {
                                edge_id,
                                tail: nodes[&tail],
                                head: nodes[&head],
                                label: "p_cut".to_string(),
                                mass_key: None,
                                signature: MomentumSignature {
                                    loop_signature: vec![0; loops.len()],
                                    external_signature: vec![1],
                                },
                                had_pow: false,
                            });
                            parsed
                                .initial_state_cut_edges
                                .push(ParsedGraphInitialStateCutEdge {
                                    edge_id,
                                    external_id: 0,
                                    external_sign: 1,
                                });
                        }
                        let validation = crate::validate_parsed_graph(&parsed);
                        assert!(validation.ok);
                        assert!(validation.vertex_external_balance_info.is_empty());
                        let input = EvaluationInput {
                            external_momenta: if has_external {
                                vec![if generic_spatial_momenta {
                                    [0.37, 0.07, -0.11, 0.23]
                                } else {
                                    [0.37, 0.0, 0.0, 0.0]
                                }]
                            } else {
                                Vec::new()
                            },
                            loop_spatial_momenta: loops
                                .iter()
                                .map(|&loop_id| {
                                    if generic_spatial_momenta {
                                        [
                                            [0.21, -0.32, 0.17],
                                            [-0.27, 0.19, 0.41],
                                            [0.13, 0.37, -0.29],
                                        ][loop_id]
                                    } else {
                                        [0.0; 3]
                                    }
                                })
                                .collect(),
                            masses: edge_ids
                                .iter()
                                .map(|&edge_id| edges[edge_id].4)
                                .chain(local_cut.map(|_| 0.0))
                                .collect(),
                            uniform_scale: None,
                        };
                        let generated = generate_3d_expression(
                            &parsed,
                            &Generate3DExpressionOptions {
                                medium_mode,
                                ..Default::default()
                            },
                        )
                        .unwrap();
                        let expression = &generated.expression;
                        if medium_mode == MediumMode::ThermodynamicEquilibrium {
                            assert_eq!(expression.orientations.len(), 1 << edge_ids.len());
                        }
                        let evaluator = ExpressionEvaluator::new(&parsed, expression, &input);
                        let denominator_energies = &evaluator.internal_energies[..edge_ids.len()];
                        let distribution = |edge: usize, sign, order| {
                            let coth = 1.0 / (evaluator.internal_energies[edge] / 2.0).tanh();
                            bose_distribution_derivative(coth, sign, order)
                        };
                        let mut value = 0.0;
                        for (orientation_id, orientation) in
                            expression.orientations.iter().enumerate()
                        {
                            assert!(!orientation.variants.is_empty());
                            for variant in &orientation.variants {
                                let thermal = variant.thermal_weight.evaluate(distribution);
                                let term =
                                    evaluator.scalar_variant_value(variant, thermal).unwrap();
                                assert!(
                                    term.is_finite(),
                                    "{name}, {medium_mode:?}, part {part}, orientation {orientation_id}"
                                );
                                value += term;
                            }
                        }
                        value *= crate::CffGlobalPrefactorSign::from_exponent(edge_ids.len())
                            .product(generated.source_frame)
                            .factor() as f64;
                        if part != 0 {
                            // Independent one-loop signed residue sum, including
                            // both Bose-weighted poles in thermal mode. The
                            // zero-spatial triangle+bubble retains the original
                            // p0=.37, masses=(.8,1.1,1.3,.9,1.2) contour oracle.
                            let mut expected = 0.0;
                            for (edge, &energy) in denominator_energies.iter().enumerate() {
                                let shift = f64::from(edges[edge_ids[edge]].3) * 0.37;
                                for sign in [-1, 1] {
                                    let weight = if denominator_energies.len() == 1 {
                                        // A tadpole averages the two contour closures.
                                        if medium_mode == MediumMode::Vacuum {
                                            0.5
                                        } else {
                                            distribution(edge, 0, 0)
                                        }
                                    } else if medium_mode == MediumMode::Vacuum {
                                        if sign == 1 { 1.0 } else { 0.0 }
                                    } else {
                                        distribution(edge, sign, 0)
                                    };
                                    let pole = f64::from(sign) * energy - shift;
                                    let other_denominators = denominator_energies
                                        .iter()
                                        .enumerate()
                                        .filter(|(other, _)| *other != edge)
                                        .map(|(other, other_energy)| {
                                            let other_shift =
                                                f64::from(edges[edge_ids[other]].3) * 0.37;
                                            (pole + other_shift).powi(2) - other_energy.powi(2)
                                        })
                                        .product::<f64>();
                                    expected -= weight / (2.0 * energy * other_denominators);
                                }
                            }
                            let scale = value.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
                            assert!(
                                (value - expected).abs() <= 1.0e-10 * scale,
                                "{name}, {medium_mode:?}, part {part}: generated={value:.17e}, residues={expected:.17e}"
                            );
                        }
                        values.push(value);
                    }
                    let actual = values[0];
                    let expected = values[1..].iter().product::<f64>();
                    let scale = actual.abs().max(expected.abs()).max(f64::MIN_POSITIVE);
                    assert!(
                        actual.is_finite() && (actual - expected).abs() <= 1.0e-10 * scale,
                        "{name}, {medium_mode:?}, generic_spatial_momenta={generic_spatial_momenta}: intact={actual:.17e}, product={expected:.17e}"
                    );
                }
            }
        }
    }

    #[test]
    fn thermal_fermi_mass_cycle_matches_cff_for_both_charge_signs_and_routings() {
        use linnet::half_edge::involution::{EdgeIndex, Orientation};

        for (reversed, repeated) in itertools::iproduct!([false, true], [false, true]) {
            let parsed = ParsedGraph {
                internal_edges: (0..2)
                    .map(|edge_id| ParsedGraphInternalEdge {
                        edge_id,
                        tail: if reversed { 1 - edge_id } else { edge_id },
                        head: if reversed { edge_id } else { 1 - edge_id },
                        label: format!("q{edge_id}"),
                        mass_key: Some(format!("m{}", if repeated { 0 } else { edge_id })),
                        signature: MomentumSignature {
                            loop_signature: vec![if reversed { -1 } else { 1 }],
                            external_signature: Vec::new(),
                        },
                        had_pow: false,
                    })
                    .collect(),
                external_edges: Vec::new(),
                initial_state_cut_edges: Vec::new(),
                loop_names: vec!["k".to_string()],
                external_names: Vec::new(),
                node_name_to_internal: BTreeMap::from([
                    ("v0".to_string(), 0),
                    ("v1".to_string(), 1),
                ]),
            };
            let input = EvaluationInput {
                external_momenta: Vec::new(),
                loop_spatial_momenta: vec![[0.6, 0.0, 0.0]],
                masses: vec![1.0, if repeated { 1.0 } else { 2.0 }],
                uniform_scale: Some(0.73),
            };
            for representation in [RepresentationMode::Cff, RepresentationMode::Ltd] {
                let generated = generate_3d_expression(
                    &parsed,
                    &Generate3DExpressionOptions {
                        representation,
                        medium_mode: MediumMode::ThermodynamicEquilibrium,
                        energy_degree_bounds: Some(vec![(0, 1)]),
                        numerator_sampling_scale: NumeratorSamplingScaleMode::All,
                        ..Default::default()
                    },
                )
                .unwrap();
                let expression = &generated.expression;
                assert_eq!(
                    expression
                        .orientations
                        .iter()
                        .flat_map(|orientation| &orientation.variants)
                        .flat_map(|variant| &variant.thermal_weight.distributions)
                        .any(|factor| factor.derivative_order == 1),
                    repeated,
                    "{representation:?}, repeated={repeated}: distribution derivative"
                );
                let evaluator = ExpressionEvaluator::new(&parsed, expression, &input);
                let energies = &evaluator.internal_energies;
                let mut branch = expression.clone();
                branch.orientations.clear();
                for (beta, mu, odd) in
                    itertools::iproduct!([0.7_f64, 2.0], [-1.5_f64, 0.0, 1.5], [false, true])
                {
                    let numerator =
                        NumeratorExpr::parse(if odd { "edges[0][0]" } else { "1" }).unwrap();
                    let mut actual = 0.0;
                    for orientation in &expression.orientations {
                        branch.orientations = vec![orientation.clone()].into();
                        let distribution = |edge: usize, sign: i32, order| {
                            assert!(order <= usize::from(repeated));
                            let pole = match orientation.data.orientation[EdgeIndex(edge)] {
                                Orientation::Default => 1.0,
                                Orientation::Reversed => -1.0,
                                Orientation::Undirected => panic!("unoriented thermal pole"),
                            };
                            let occupation =
                                1.0 / ((beta * (energies[edge] - pole * mu)).exp() + 1.0);
                            match order {
                                0 => (1.0 + f64::from(sign)) / 2.0 - occupation,
                                1 => beta * occupation * (1.0 - occupation),
                                _ => unreachable!(),
                            }
                        };
                        for variant in &orientation.variants {
                            branch.orientations[OrientationID(0)].variants = vec![variant.clone()];
                            actual += variant.thermal_weight.evaluate(distribution)
                                * ExpressionEvaluator::new(&parsed, &branch, &input)
                                    .evaluate(&numerator)
                                    .unwrap()
                                    .value;
                        }
                    }
                    actual *= generated.source_conversion();
                    // Partial fractions for distinct masses; differentiating the
                    // single-propagator contour in m^2 gives the doubled pole.
                    // Odd moments distinguish particle and antiparticle derivatives.
                    let expected = if repeated {
                        let energy = energies[0];
                        let particle = 1.0 / ((beta * (energy - mu)).exp() + 1.0);
                        let antiparticle = 1.0 / ((beta * (energy + mu)).exp() + 1.0);
                        let particle_derivative = -beta * particle * (1.0 - particle);
                        let antiparticle_derivative = -beta * antiparticle * (1.0 - antiparticle);
                        if odd {
                            (particle_derivative - antiparticle_derivative) / (4.0 * energy)
                        } else {
                            (1.0 - particle - antiparticle) / (4.0 * energy.powi(3))
                                + (particle_derivative + antiparticle_derivative)
                                    / (4.0 * energy.powi(2))
                        }
                    } else {
                        (0..2)
                            .map(|edge| {
                                let energy = energies[edge];
                                let particle = 1.0 / ((beta * (energy - mu)).exp() + 1.0);
                                let antiparticle = 1.0 / ((beta * (energy + mu)).exp() + 1.0);
                                let moment = if odd {
                                    (particle - antiparticle) / 2.0
                                } else {
                                    -(1.0 - particle - antiparticle) / (2.0 * energy)
                                };
                                moment
                                    / (input.masses[edge].powi(2) - input.masses[1 - edge].powi(2))
                            })
                            .sum::<f64>()
                    };
                    assert!(
                        (actual - expected).abs() <= 2.0e-11 * expected.abs().max(1.0 / 3.0),
                        "{representation:?}, reversed={reversed}, repeated={repeated}, beta={beta}, mu={mu}, odd={odd}: {actual:.17e} != {expected:.17e}"
                    );
                }
            }
        }
    }

    #[test]
    fn thermal_scalar_bose_references() {
        use linnet::half_edge::involution::EdgeIndex;
        use symbolica::{
            atom::{Atom, AtomCore},
            domains::float::Float,
            function, symbol,
        };

        use crate::{ThermalDistributionCall, expression::AllOrientations, symbols::S};

        // The ring and bugblatter references were cross-checked by evaluating
        // their factorized CFF expressions at 50 and 80 decimal digits from exact
        // decimal momenta. Both agree within binary64 rounding; the larger
        // tolerances below retain the sensitive f64 cancellation probes.
        for (name, edges, signatures, points, surface_counts) in [
            (
                "thermal_bubble",
                vec![(0, 1), (1, 0)],
                vec![vec![1], vec![1]],
                vec![(vec![[1.0, 2.0, 3.0]], 9.236_597_515_492_299e-4, 1.0e-15)],
                (2, 2),
            ),
            (
                "thermal_mercedes",
                vec![(0, 1), (1, 2), (2, 0), (1, 3), (3, 0), (2, 3)],
                vec![
                    vec![1, 0, 0],
                    vec![0, 1, 0],
                    vec![0, 0, 1],
                    vec![1, -1, 0],
                    vec![1, 0, -1],
                    vec![0, 1, -1],
                ],
                vec![(
                    vec![[1.1, -2.0, 1.3], [2.7, 2.1, -2.4], [0.2, 1.4, -0.6]],
                    7.510_957_576_577_536e-7,
                    1.0e-14,
                )],
                (7, 33),
            ),
            (
                "thermal_eight",
                vec![(0, 0), (0, 0)],
                vec![vec![1, 0], vec![0, 1]],
                vec![
                    (
                        vec![[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]],
                        9.978_988_858_570_828,
                        1.0e-14,
                    ),
                    (
                        vec![[1.1, 0.2, 0.3], [0.4, 0.5, 0.6]],
                        1.143_176_604_199_321,
                        1.0e-14,
                    ),
                ],
                (0, 0),
            ),
            (
                "thermal_triangle",
                vec![(0, 1), (1, 2), (2, 0)],
                vec![vec![1], vec![1], vec![1]],
                vec![
                    (vec![[0.1, 0.2, 0.3]], 3.644_315_196_044_68e2, 1.0e-14),
                    (vec![[1.3, 1.2, 0.1]], 3.232_700_472_845_54e-2, 1.0e-14),
                ],
                (3, 0),
            ),
            (
                "thermal_box",
                vec![(0, 1), (1, 2), (2, 3), (3, 0)],
                vec![vec![1], vec![1], vec![1], vec![1]],
                vec![
                    (vec![[0.1, 0.2, 0.3]], 2.603_082_049_961_321e3, 1.0e-14),
                    (vec![[1.3, 1.2, 0.1]], 1.028_743_567_114_515e-2, 1.0e-14),
                ],
                (6, 0),
            ),
            (
                "thermal_bubble_chain",
                vec![(0, 0), (0, 1), (1, 0), (1, 1)],
                vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 1, 0], vec![0, 0, 1]],
                vec![
                    (
                        vec![[0.1, 0.2, 0.3], [0.4, 0.5, 0.6], [0.7, 0.8, 0.9]],
                        7.272_248_247_929_602_4,
                        1.0e-14,
                    ),
                    (
                        vec![[1.1, 0.2, 0.3], [0.4, 1.5, 0.6], [0.7, 0.8, 1.9]],
                        3.140_465_809_410_901_4e-2,
                        1.0e-14,
                    ),
                ],
                (1, 0),
            ),
            (
                "thermal_ring",
                vec![(0, 1), (1, 0), (1, 2), (2, 3), (3, 2), (3, 0)],
                vec![
                    vec![1, 0, 0],
                    vec![1, -1, 0],
                    vec![0, 1, 0],
                    vec![0, 0, 1],
                    vec![0, -1, 1],
                    vec![0, 1, 0],
                ],
                vec![
                    (
                        vec![[0.1, 0.2, 0.3], [0.4, 0.5, 0.6], [0.7, 0.8, 0.9]],
                        8.524_796_385_080_671e1,
                        // This near-H-surface cancellation probe (min |H| ≈ 4.27e-3)
                        // shows about 2e-11 relative error in f64 evaluation.
                        3.0e-11,
                    ),
                    (
                        vec![[1.1, 0.2, 0.3], [0.4, 1.5, 0.6], [0.7, 0.8, 1.9]],
                        4.048_992_143_144_149e-3,
                        1.0e-14,
                    ),
                ],
                (6, 19),
            ),
            (
                "thermal_triangle_tadpoles",
                vec![(0, 0), (0, 1), (1, 2), (2, 0), (1, 1), (2, 2)],
                vec![
                    vec![1, 0, 0, 0],
                    vec![0, 1, 0, 0],
                    vec![0, 1, 0, 0],
                    vec![0, 1, 0, 0],
                    vec![0, 0, 1, 0],
                    vec![0, 0, 0, 1],
                ],
                vec![
                    (
                        vec![
                            [0.1, 0.2, 0.3],
                            [0.5, 0.4, 0.6],
                            [0.9, 0.8, 0.7],
                            [1.1, 1.2, 1.3],
                        ],
                        2.909_296_300_604_124,
                        1.0e-14,
                    ),
                    (
                        vec![
                            [1.1, 0.2, 0.3],
                            [0.5, 1.4, 0.6],
                            [0.9, 1.8, 0.7],
                            [1.1, 2.2, 1.3],
                        ],
                        2.956_965_500_316_591e-3,
                        1.0e-14,
                    ),
                ],
                (3, 0),
            ),
            (
                "thermal_bugblatter",
                vec![
                    (3, 0),
                    (4, 3),
                    (0, 1),
                    (1, 4),
                    (2, 5),
                    (5, 4),
                    (1, 2),
                    (3, 5),
                    (2, 0),
                ],
                vec![
                    vec![1, 0, 0, 0],
                    vec![0, 1, 0, 0],
                    vec![0, 0, 1, 0],
                    vec![0, 0, 0, 1],
                    vec![1, 0, 0, -1],
                    vec![0, 1, 0, -1],
                    vec![0, 0, 1, -1],
                    vec![-1, 1, 0, 0],
                    vec![-1, 0, 1, 0],
                ],
                vec![
                    (
                        vec![
                            [0.1, 0.2, 0.3],
                            [0.5, 0.4, 0.6],
                            [0.9, 0.8, 0.7],
                            [1.1, 1.2, 1.3],
                        ],
                        1.308_467_742_357_907_9,
                        // Cancelling variants have sum |term| / |sum| ≈ 2.5e5;
                        // f64 evaluation has about 4e-11 relative error.
                        1.0e-10,
                    ),
                    (
                        vec![
                            [1.1, 0.2, 0.3],
                            [0.5, 1.4, 0.6],
                            [0.9, 1.8, 0.7],
                            [1.1, 2.2, 1.3],
                        ],
                        3.799_072_627_985_78e-4,
                        // Cancellation remains here (sum |term| / |sum| ≈ 158),
                        // with about 2e-14 relative error in f64 evaluation.
                        1.0e-13,
                    ),
                ],
                (22, 174),
            ),
        ] {
            let bubble = name == "thermal_bubble";
            let n_loops = signatures[0].len();
            let n_nodes = edges
                .iter()
                .flat_map(|(tail, head)| [tail, head])
                .max()
                .unwrap()
                + 1;
            let parsed = ParsedGraph {
                internal_edges: edges
                    .into_iter()
                    .zip(signatures)
                    .enumerate()
                    .map(
                        |(edge_id, ((tail, head), loop_signature))| ParsedGraphInternalEdge {
                            edge_id,
                            tail,
                            head,
                            label: format!("q{edge_id}"),
                            mass_key: None,
                            signature: MomentumSignature {
                                loop_signature,
                                external_signature: if bubble {
                                    vec![i32::from(edge_id == 1)]
                                } else {
                                    Vec::new()
                                },
                            },
                            had_pow: false,
                        },
                    )
                    .collect(),
                external_edges: if bubble {
                    vec![
                        ParsedGraphExternalEdge {
                            edge_id: 10_000_000,
                            source: None,
                            destination: Some(1),
                            label: "p1".to_string(),
                            external_coefficients: vec![1],
                        },
                        ParsedGraphExternalEdge {
                            edge_id: 10_000_001,
                            source: Some(0),
                            destination: None,
                            label: "-p1".to_string(),
                            external_coefficients: vec![-1],
                        },
                    ]
                } else {
                    Vec::new()
                },
                initial_state_cut_edges: Vec::new(),
                loop_names: (0..n_loops).map(|index| format!("k{index}")).collect(),
                external_names: if bubble {
                    vec!["p1".to_string()]
                } else {
                    Vec::new()
                },
                node_name_to_internal: (0..n_nodes)
                    .map(|node| (format!("v{node}"), node))
                    .collect(),
            };
            let generated = generate_3d_expression(
                &parsed,
                &Generate3DExpressionOptions {
                    medium_mode: MediumMode::ThermodynamicEquilibrium,
                    ..Default::default()
                },
            )
            .unwrap();
            let expression = &generated.expression;
            let ltd = generate_3d_expression(
                &parsed,
                &Generate3DExpressionOptions {
                    representation: RepresentationMode::Ltd,
                    medium_mode: MediumMode::ThermodynamicEquilibrium,
                    energy_degree_bounds: Some(Vec::new()),
                    ..Default::default()
                },
            )
            .unwrap();
            assert_eq!(
                expression.orientations.len(),
                1 << parsed.internal_edges.len(),
                "{name}"
            );
            for (kind, expected) in [
                (LinearSurfaceKind::Esurface, surface_counts.0),
                (LinearSurfaceKind::Hsurface, surface_counts.1),
            ] {
                assert_eq!(
                    expression
                        .surfaces
                        .linear_surface_cache
                        .iter()
                        .filter(|surface| surface.kind == kind)
                        .count(),
                    expected,
                    "{name}: {kind:?} count",
                );
            }
            for (point, (loop_spatial_momenta, reference, tolerance)) in
                points.into_iter().enumerate()
            {
                let input = EvaluationInput {
                    external_momenta: if bubble {
                        vec![[1.0, 3.0, 4.0, 5.0]]
                    } else {
                        Vec::new()
                    },
                    loop_spatial_momenta,
                    masses: vec![0.0; parsed.internal_edges.len()],
                    uniform_scale: None,
                };
                let evaluator = ExpressionEvaluator::new(&parsed, expression, &input);
                // The existing thermal scalar oracles use bosonic distributions at beta=1, mu=0.
                // Evaluate those explicit test inputs without giving the model-free
                // standalone evaluator an implicit choice of particle statistics.
                let distribution = |edge: usize, sign: i32, derivative_order| {
                    let coth = 1.0 / (evaluator.internal_energies[edge] / 2.0).tanh();
                    bose_distribution_derivative(coth, sign, derivative_order)
                };
                let mut result = 0.0;
                for variant in expression
                    .orientations
                    .iter()
                    .flat_map(|orientation| &orientation.variants)
                {
                    let thermal = variant.thermal_weight.evaluate(distribution);
                    result += evaluator.scalar_variant_value(variant, thermal).unwrap();
                }
                // These references include positive 1/(2E) factors, without the
                // shared engine's contour sign or the physical i^L phase.
                result *= generated.source_frame.factor() as f64;
                let difference = ((result - reference) / result).abs();
                assert!(
                    difference < tolerance,
                    "{name}, point {point}: {result:e} != {reference:e} (difference {difference:e} is larger than relative tolerance {tolerance:e})",
                );
                // LTD retains more cancelling dual denominators than CFF.
                // Check the same momenta at 128 bits, including the on-shell
                // energies and occupations, rather than relaxing this oracle.
                let precision = 128;
                let mut constants = std::collections::HashMap::<Atom, Float>::new();
                let empty = std::collections::HashMap::<Atom, Float>::new();
                for edge in &parsed.internal_edges {
                    let mut energy_squared = Atom::num(
                        Float::with_val(precision, input.masses[edge.edge_id]).to_rational(),
                    )
                    .pow(2);
                    for axis in 0..3 {
                        let momentum = edge.signature.loop_signature.iter().enumerate().fold(
                            Atom::Zero,
                            |sum, (loop_id, coefficient)| {
                                sum + Atom::num(*coefficient)
                                    * Atom::num(
                                        Float::with_val(
                                            precision,
                                            input.loop_spatial_momenta[loop_id][axis],
                                        )
                                        .to_rational(),
                                    )
                            },
                        );
                        let momentum = edge.signature.external_signature.iter().enumerate().fold(
                            momentum,
                            |sum, (external_id, coefficient)| {
                                sum + Atom::num(*coefficient)
                                    * Atom::num(
                                        Float::with_val(
                                            precision,
                                            input.external_momenta[external_id][axis + 1],
                                        )
                                        .to_rational(),
                                    )
                            },
                        );
                        energy_squared += momentum.pow(2);
                    }
                    constants.insert(
                        S.ose(EdgeIndex(edge.edge_id)),
                        energy_squared
                            .sqrt()
                            .evaluate_with_prec(&empty, precision)
                            .unwrap(),
                    );
                }
                for (index, momentum) in input.external_momenta.iter().enumerate() {
                    constants.insert(
                        LinearEnergyExpr::external(EdgeIndex(index), 1).to_atom(&[]),
                        Float::with_val(precision, momentum[0]),
                    );
                }
                let weight = symbol!("thermal_scalar_weight_");
                let energy = symbol!("thermal_scalar_energy");
                let occupation = (Atom::var(energy).exp() - Atom::one()).pow(-1);
                let atom = ltd
                    .expression
                    .surfaces
                    .substitute_energies(&ltd.expression.to_atom(AllOrientations), &[])
                    .replace(function!(S.thermal_weight_wrapper, weight))
                    .with(weight)
                    .replace_map(|term, _, out| {
                        if let Ok(call) = ThermalDistributionCall::try_from(term) {
                            let distribution = if call.derivative_order == 0 {
                                (Atom::one() + call.thermal_sign) / Atom::num(2) + &occupation
                            } else {
                                (0..call.derivative_order)
                                    .fold(occupation.clone(), |value, _| value.derivative(energy))
                            };
                            **out = distribution.replace(energy).with(S.ose(call.edge));
                        }
                    });
                let contour = atom
                    .evaluate_with_prec(&constants, precision)
                    .unwrap()
                    .to_rational()
                    .to_f64();
                let expected = reference
                    * crate::CffGlobalPrefactorSign::from_exponent(
                        parsed.denominator_internal_edge_ids().len(),
                    )
                    .factor() as f64;
                assert!(
                    (contour - expected).abs() <= 2.0e-10 * expected.abs(),
                    "{name}, point {point}: LTD contour {contour:e} != {expected:e}"
                );
            }
        }
    }
}
