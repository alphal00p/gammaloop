//! The documentation playground's kernel: one live drawing of one DOT graph.
//!
//! [`Playground`] owns a solver session, the drawing styles read from DOT, and
//! the view of the result. It steps the solver, moves and pins vertices, rolls
//! a cross-section strip into its annulus, and exports the geometry on screen.
//! The browser reaches it through `wasm_playground`, which only moves JSON;
//! everything here also compiles natively, where the tests below run.
//!
//! Frame coordinates are layout units with `y` pointing up, already in the
//! displayed (possibly rolled) view. Drag targets use the same coordinates.
mod export;
#[cfg(test)]
mod hero;
mod labels;
mod live;
#[cfg(test)]
mod lu_workbench;
mod order;
mod pins;
mod presets;
mod roll;
mod style;

use std::collections::BTreeMap;
use std::mem;

use cgmath::{Point2, Vector2, Zero};
use linnet::half_edge::involution::{EdgeIndex, Flow, HedgePair};
use linnet::half_edge::layout::impred::ImpredConfig;
use linnet::half_edge::{HedgeGraph, NodeIndex};
use linnet::parser;
use linnet::parser::set::DotGraphSet;
use linnet::parser::{
    DotEdgeData, DotGraph, DotHedgeData, DotVertexData, GlobalData, HedgeParseError,
};
use serde::de::Error as DeError;
use serde::{Deserialize, Serialize};
use serde_json::{json, Map, Value};
use thiserror::Error;

use crate::overlays::{AnnulusOptions, AnnulusTransform};
use crate::streaming::{ImpredStream, LayoutFrame, SteeredLayoutStream};
use crate::svg::labels::{LabelError, LabelSource, Typeset};
use crate::svg::overlays as svg_overlays;
use crate::svg::overlays::{AnnulusOverlay, CutOverlay, SceneOverlays, SeamOverlay};
use crate::svg::{Laid, Scene, UNIT};
use crate::{
    Constraint, LayoutConfig, PointConstraint, TypstDotEdge, TypstGraph, TypstGraphSpec, TypstPoint,
};

pub(crate) use export::{Positions, SvgOptions};
pub(crate) use live::Frame;
pub(crate) use presets::PRESETS;

use live::View;
use style::{EdgeStyle, Label, NodeStyle};

/// Larger graphs would stall the page's main thread for seconds.
const MAX_ELEMENTS: usize = 400;
/// Fraction of the remaining distance the annulus covers in one frame.
const FOLLOW_RATE: f64 = 0.12;
/// Closer than this, a followed value is at its target.
const FOLLOWED: f64 = 1e-3;
/// Where the cooling schedule resumes when a vertex is released: warm enough to
/// drift back into the layout, too cool to stir up the rest.
const RELEASED: f64 = 0.7;
/// Most force iterations before the first frame, spent leaving the line on which
/// the start places every vertex and the first lurch of a stretched start,
/// unless they would take half of the schedule. The solver itself spreads a
/// start on one exact line across the plane, so only a nearly flat start, such
/// as the Petersen graph's, takes a few.
const UNFOLD_LIMIT: usize = 1600;
/// Free vertices whose spread across is below this fraction of their spread
/// along still lie on the line of the start.
const FLAT: f64 = 0.15;
/// Iterations between two checks whether a solve run to its end has finished.
const RUN_BATCH: usize = 100;
/// Where the cooling schedule resumes in a drawing that continues an earlier
/// frame: warm enough to settle a changed graph, such as one whose cut opens,
/// too cool to rearrange it.
const WARM_START: f64 = 0.55;

/// Why a graph cannot be drawn or changed, worded for the editor's banner.
#[derive(Debug, Error)]
pub(crate) enum PlaygroundError {
    /// The request is not the JSON this kernel expects.
    #[error("invalid playground request: {0}")]
    Request(#[source] serde_json::Error),
    /// The solver settings are out of range or misspelled.
    #[error("invalid solver settings: {0}")]
    Settings(#[source] serde_json::Error),
    /// The editor text is not DOT, or its records are inconsistent.
    #[error("{0}")]
    Dot(#[from] HedgeParseError<(), (), (), ()>),
    /// The editor holds no graph at all.
    #[error("the source holds no graph: write one such as `digraph {{ a -> b; }}`")]
    NoGraph,
    /// Nothing would be drawn.
    #[error("the graph is empty: add an edge such as `a -> b;`")]
    Empty,
    /// The graph is too large to lay out between two frames.
    #[error(
        "the live playground is limited to {MAX_ELEMENTS} vertices and edges; this graph has {0}"
    )]
    TooLarge(usize),
    /// A label cannot be typeset.
    #[error("invalid label: {0}")]
    Label(#[from] LabelError),
    /// Extra attributes name an edge that the graph does not have.
    #[error("the graph has no edge {0}")]
    UnknownEdge(usize),
    /// The start geometry does not fit the graph or its solver.
    #[error("cannot continue from this start: {0}")]
    Start(&'static str),
    /// The solver or the renderer rejected the graph.
    #[error("{0}")]
    Layout(String),
}

impl From<String> for PlaygroundError {
    fn from(message: String) -> Self {
        Self::Layout(message)
    }
}

type Result<T> = std::result::Result<T, PlaygroundError>;

/// The layout engines a request can select.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum SolverKind {
    /// Crossing-preserving forces from a planar embedding; vertices can be dragged.
    #[default]
    Impred,
    /// Springs and repulsion, flattened from three dimensions.
    Force,
    /// The force energy with thermal moves that untangle crossings.
    Anneal,
    /// Graphviz-like ranks, solved in one step.
    Layered,
}

/// Linnest's `layout` arguments for one solver, as Typst literals in the order a
/// document lists them.
type Arguments = Vec<(&'static str, String)>;

/// Typst `layout`'s own natural-length multiplier, which it scales by `spacing`
/// for every solver. Force edges then come out about as long as ImPrEd's, so
/// `spacing` reads the same in both, and a document needs no `length-scale`.
const TYPST_LENGTH_SCALE: f64 = 0.35;
/// Initial force step at unit attraction and spread. Linnest's default of 0.81
/// is far beyond the stability limit of its springs: every point jumps the full
/// `delta` clamp back and forth each iteration and the live view only shakes.
/// Below this step, neighboring iterations of every preset move each vertex the
/// same way, from the first frame on, under any slider setting.
const FORCE_STEP: f64 = 0.025;
/// Force steps per cooling epoch. With [`FORCE_EPOCHS`], every preset at any
/// slider setting settles in 400 to 600 iterations, about a second of the live
/// view, and Linnest's own 100 steps of 30 epochs would only cool a layout
/// that has long stopped.
const FORCE_ITERATIONS: usize = 40;
/// Cooling epochs of the force schedule; see [`FORCE_ITERATIONS`].
const FORCE_EPOCHS: usize = 15;
/// Basin hops, or stochastic FIRE steps per epoch, of the annealing schedule.
const ANNEAL_ITERATIONS: usize = 40;
/// Cooling epochs of the annealing schedule. Spread over the default hops, they
/// cool basin hopping by about its own calibrated 0.92 per hop.
const ANNEAL_EPOCHS: usize = 20;
/// Most basin hops a request may schedule. Each hop relaxes a whole candidate
/// layout, so a hop costs dozens of force iterations.
const MAX_HOPS: usize = 500;
/// Largest annealing temperature a request may set, in squared natural lengths.
const MAX_TEMPERATURE: f64 = 10.0;
/// Largest crossing penalty a request may set, in squared natural lengths.
const MAX_CROSSING_PENALTY: f64 = 1_000.0;
/// Largest unified multiplier, ratio or depth a request may set. Larger values
/// only give degenerate layouts, or overflow.
const MAX_MULTIPLIER: f64 = 100.0;
/// Largest force step a request may set; see [`FORCE_STEP`].
const MAX_STEP: f64 = 10.0;
/// Most solver iterations a request may schedule, so that neither the live view
/// nor a Typst export stalls the page.
const MAX_ITERATIONS: usize = 50_000;
/// Most bend points ImPrEd can give a leg.
const MAX_LEG_BENDS: usize = 3;
/// External pull of the force solver at `pull: 1`, ImPrEd's own baseline. Legs
/// then leave the drawing the way they leave ImPrEd's, where Linnest's force
/// default of no pull lets them fold back over the graph. A document states it
/// as `external-pull`, which `layout` multiplies by `pull` as here.
const FORCE_PULL: f64 = 0.45;
/// Rank distance of a layered layout at `spacing: 1`, in natural lengths.
const LAYERED_RANK_SPACING: f64 = 1.6;

/// A Typst float literal that parses back to `value`.
fn typst_float(value: f64) -> String {
    format!("{value:?}")
}

/// Write a unified multiplier unless it has its default of 1.
fn push_multiplier(arguments: &mut Arguments, name: &'static str, value: f64) {
    if value != 1.0 {
        arguments.push((name, typst_float(value)));
    }
}

/// Write an argument unless it has the value Linnest's `layout` assumes.
fn push_unless<T: PartialEq + ToString>(
    arguments: &mut Arguments,
    name: &'static str,
    value: T,
    assumed: T,
) {
    if value != assumed {
        arguments.push((name, value.to_string()));
    }
}

fn settings_error(message: String) -> PlaygroundError {
    PlaygroundError::Settings(serde_json::Error::custom(message))
}

/// Reject a setting outside `(low, high]`, or outside `[low, high]` if `low`
/// itself is allowed.
fn check_number(name: &str, value: f64, (low, low_allowed): (f64, bool), high: f64) -> Result<()> {
    if value.is_finite() && (value > low || low_allowed && value == low) && value <= high {
        return Ok(());
    }
    let above = if low_allowed {
        "at least"
    } else {
        "greater than"
    };
    Err(settings_error(format!(
        "{name} must be {above} {low} and at most {high}, not {value:?}"
    )))
}

/// Reject a count outside `[low, high]`.
fn check_count(name: &str, value: usize, low: usize, high: usize) -> Result<()> {
    if (low..=high).contains(&value) {
        Ok(())
    } else {
        Err(settings_error(format!(
            "{name} must be between {low} and {high}, not {value}"
        )))
    }
}

/// Reject unified multipliers that Linnest's `layout` refuses, and those that
/// no slider reaches by orders of magnitude.
fn check_multipliers(multipliers: &[(&str, f64, bool)]) -> Result<()> {
    for &(name, value, zero_allowed) in multipliers {
        check_number(name, value, (0.0, zero_allowed), MAX_MULTIPLIER)?;
    }
    Ok(())
}

/// ImPrEd settings: Linnest's unified `layout` arguments, which multiply
/// ImPrEd's own baselines, and three of ImPrEd's routing options.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct ImpredOptions {
    iterations: usize,
    spacing: f64,
    external_length: f64,
    attraction: f64,
    spread: f64,
    pull: f64,
    edge_clearance: f64,
    edge_repulsion: f64,
    parallel_balance: f64,
    external_max_points: usize,
}

impl Default for ImpredOptions {
    fn default() -> Self {
        let defaults = ImpredConfig::default();
        Self {
            iterations: defaults.steps,
            spacing: 1.0,
            external_length: 1.0,
            attraction: 1.0,
            spread: 1.0,
            pull: 1.0,
            edge_clearance: 1.0,
            edge_repulsion: 1.0,
            parallel_balance: defaults.parallel_attraction_balance,
            external_max_points: defaults.external_max_points,
        }
    }
}

impl ImpredOptions {
    /// The divisor of every ImPrEd force. Stiffer springs, stronger
    /// repulsion and a stronger leg pull lower its stability limit in
    /// proportion, like the force solver's, and past it each step overshoots
    /// the last: the drawing then ends wherever the final swing leaves it,
    /// which the last bit of a platform's floating point decides. Edge
    /// clearance compounds with them instead: it widens the vertex-edge
    /// repulsion and strengthens it alike, so a vertex that the other forces
    /// press against an edge is pushed back harder by every one of them. Over
    /// the sliders' whole range, a maximum with it still swings on the
    /// Petersen graph and the X-box, and this product does not. Dividing
    /// every force alike keeps their balance, and with it the layout, at
    /// steps as stable as the defaults' (see [`Springs::solver_step`]). Edge
    /// repulsion multiplies the spread between edge points only, so their
    /// product counts among the strongest forces; up to its default of 1 it
    /// never exceeds the spread and leaves the scale unchanged.
    fn force_scale(&self) -> f64 {
        let strongest = self
            .attraction
            .max(self.spread)
            .max(self.spread * self.edge_repulsion)
            .max(self.pull)
            .max(1.0);
        strongest * self.edge_clearance.max(1.0)
    }

    /// The `impred-*` options these settings stand for, resolved as Linnest's
    /// `layout` resolves its unified arguments, including those that
    /// [`Self::typst_arguments`] scales by [`Self::force_scale`].
    fn layout_options(&self) -> Value {
        let base = ImpredConfig::default();
        let scale = self.force_scale();
        json!({
            "layout-algo": "impred",
            "impred-steps": self.iterations,
            "impred-spacing": base.target * self.spacing,
            "impred-external-length": self.external_length,
            "impred-attraction": base.attraction * (self.attraction / scale),
            "impred-repulsion": base.repulsion * (self.spread / scale),
            "impred-pull": base.pull * (self.pull / scale),
            "impred-edge-clearance": base.edge_clearance * self.edge_clearance,
            "impred-node-edge-strength": base.node_edge_strength / scale * self.edge_clearance,
            // A ratio to the point repulsion, which `scale` already divides.
            "impred-edge-repulsion": base.edge_repulsion * self.edge_repulsion,
            "impred-parallel-balance": self.parallel_balance,
            "impred-external-max-points": self.external_max_points,
        })
    }

    fn typst_arguments(&self) -> Arguments {
        let defaults = Self::default();
        let scale = self.force_scale();
        let mut arguments = vec![("algorithm", "\"impred\"".to_owned())];
        push_multiplier(&mut arguments, "spacing", self.spacing);
        push_multiplier(&mut arguments, "external-length", self.external_length);
        push_multiplier(&mut arguments, "attraction", self.attraction / scale);
        push_multiplier(&mut arguments, "spread", self.spread / scale);
        push_multiplier(&mut arguments, "pull", self.pull / scale);
        push_multiplier(&mut arguments, "edge-clearance", self.edge_clearance);
        push_multiplier(&mut arguments, "edge-repulsion", self.edge_repulsion);
        if scale != 1.0 {
            // `edge-clearance` multiplies this strength as above.
            let strength = ImpredConfig::default().node_edge_strength / scale;
            arguments.push(("impred-node-edge-strength", typst_float(strength)));
        }
        push_unless(
            &mut arguments,
            "iterations",
            self.iterations,
            defaults.iterations,
        );
        if self.parallel_balance != defaults.parallel_balance {
            arguments.push((
                "impred-parallel-balance",
                typst_float(self.parallel_balance),
            ));
        }
        push_unless(
            &mut arguments,
            "impred-external-max-points",
            self.external_max_points,
            defaults.external_max_points,
        );
        arguments
    }

    fn check(&self) -> Result<()> {
        check_multipliers(&[
            ("spacing", self.spacing, false),
            ("external length", self.external_length, false),
            ("attraction", self.attraction, true),
            ("spread", self.spread, true),
            ("pull", self.pull, true),
            ("edge clearance", self.edge_clearance, false),
            ("edge repulsion", self.edge_repulsion, true),
            ("parallel balance", self.parallel_balance, true),
        ])?;
        check_count("iterations", self.iterations, 1, MAX_ITERATIONS)?;
        check_count(
            "external max points",
            self.external_max_points,
            0,
            MAX_LEG_BENDS,
        )
    }
}

/// Force settings: Linnest's unified `layout` arguments, which multiply the
/// force solver's baselines, and its own schedule.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct ForceOptions {
    /// Steps per cooling epoch.
    iterations: usize,
    spacing: f64,
    external_length: f64,
    attraction: f64,
    spread: f64,
    pull: f64,
    edge_clearance: f64,
    edge_repulsion: f64,
    depth_scale: f64,
    seed: u64,
    epochs: usize,
    step: f64,
    cool: f64,
    flattening_end: f64,
}

impl Default for ForceOptions {
    fn default() -> Self {
        let LayoutConfig {
            seed,
            depth_scale,
            flattening_end,
            schedule,
            ..
        } = LayoutConfig::default();
        Self {
            iterations: FORCE_ITERATIONS,
            spacing: 1.0,
            external_length: 1.0,
            attraction: 1.0,
            spread: 1.0,
            pull: 1.0,
            edge_clearance: 1.0,
            edge_repulsion: 1.0,
            depth_scale,
            seed,
            epochs: FORCE_EPOCHS,
            step: FORCE_STEP,
            cool: schedule.cool,
            flattening_end,
        }
    }
}

/// The unified `layout` multipliers of the solvers that share Linnest's spring
/// energy, which scale its baselines alike for force and annealing layouts.
#[derive(Clone, Copy, Debug)]
struct Springs {
    spacing: f64,
    external_length: f64,
    attraction: f64,
    spread: f64,
    pull: f64,
    edge_clearance: f64,
    edge_repulsion: f64,
}

impl Springs {
    /// The force step that starts from `step` at unit multipliers. Stiffer
    /// springs and stronger repulsion lower its stability limit in proportion,
    /// so they scale it down alike. Edge-edge repulsion, `gamma-ee` relative to
    /// the vertex repulsion, counts once it outgrows both; at the default edge
    /// repulsion it never does.
    fn solver_step(self, step: f64) -> f64 {
        let gamma_ee = LayoutConfig::default().spring.gamma_ee;
        step / self
            .attraction
            .max(self.spread)
            .max(self.spread * self.edge_repulsion * gamma_ee)
            .max(1.0)
    }

    /// Linnest's options for `algorithm` at these multipliers, resolved as its
    /// `layout` resolves the unified arguments.
    fn layout_options(self, algorithm: &str) -> Map<String, Value> {
        let LayoutConfig {
            tree_dx,
            tree_dy,
            spring,
            ..
        } = LayoutConfig::default();
        let options = json!({
            "layout-algo": algorithm,
            "length-scale": TYPST_LENGTH_SCALE * self.spacing,
            // The start spreads with the spacing too, as in Typst.
            "tree-dx": tree_dx * self.spacing,
            "tree-dy": tree_dy * self.spacing,
            "k-spring": spring.k_spring * self.attraction,
            "beta": spring.beta * self.spread,
            "gamma-ev": spring.gamma_ev * self.edge_clearance,
            "gamma-ee": spring.gamma_ee * self.edge_repulsion,
            "external-length-scale": self.external_length,
            "external-pull": FORCE_PULL * self.pull,
            "g-center": spring.g_center,
        });
        let Value::Object(options) = options else {
            unreachable!("the options are written as an object")
        };
        options
    }

    /// The `layout` arguments that select `algorithm` at these multipliers.
    fn typst_arguments(self, algorithm: &str) -> Arguments {
        let mut arguments = vec![("algorithm", format!("\"{algorithm}\""))];
        push_multiplier(&mut arguments, "spacing", self.spacing);
        push_multiplier(&mut arguments, "external-length", self.external_length);
        push_multiplier(&mut arguments, "attraction", self.attraction);
        push_multiplier(&mut arguments, "spread", self.spread);
        arguments.push(("external-pull", typst_float(FORCE_PULL)));
        push_multiplier(&mut arguments, "pull", self.pull);
        push_multiplier(&mut arguments, "edge-clearance", self.edge_clearance);
        push_multiplier(&mut arguments, "edge-repulsion", self.edge_repulsion);
        arguments
    }

    fn check(self) -> Result<()> {
        check_multipliers(&[
            ("spacing", self.spacing, false),
            ("external length", self.external_length, false),
            ("attraction", self.attraction, true),
            ("spread", self.spread, true),
            ("pull", self.pull, true),
            ("edge clearance", self.edge_clearance, false),
            ("edge repulsion", self.edge_repulsion, true),
        ])
    }
}

/// Close the `layout` arguments of a spring-energy solver.
fn push_centering(arguments: &mut Arguments) {
    // Typst's `layout` centers more weakly unless told otherwise.
    let g_center = LayoutConfig::default().spring.g_center;
    arguments.push(("g-center", typst_float(g_center)));
}

impl ForceOptions {
    fn springs(&self) -> Springs {
        Springs {
            spacing: self.spacing,
            external_length: self.external_length,
            attraction: self.attraction,
            spread: self.spread,
            pull: self.pull,
            edge_clearance: self.edge_clearance,
            edge_repulsion: self.edge_repulsion,
        }
    }

    /// The step the solver starts from; see [`Springs::solver_step`].
    fn solver_step(&self) -> f64 {
        self.springs().solver_step(self.step)
    }

    /// Linnest's force options, resolved as its `layout` resolves the unified
    /// arguments.
    fn layout_options(&self) -> Value {
        let mut options = self.springs().layout_options("force");
        options.extend([
            ("steps".to_owned(), json!(self.iterations)),
            ("epochs".to_owned(), json!(self.epochs)),
            ("seed".to_owned(), json!(self.seed)),
            ("step".to_owned(), json!(self.solver_step())),
            ("cool".to_owned(), json!(self.cool)),
            ("depth-scale".to_owned(), json!(self.depth_scale)),
            ("flattening-end".to_owned(), json!(self.flattening_end)),
        ]);
        Value::Object(options)
    }

    fn typst_arguments(&self) -> Arguments {
        let LayoutConfig {
            seed,
            step,
            depth_scale,
            flattening_end,
            schedule,
            ..
        } = LayoutConfig::default();
        let mut arguments = self.springs().typst_arguments("force");
        push_unless(
            &mut arguments,
            "iterations",
            self.iterations,
            schedule.steps,
        );
        if self.depth_scale != depth_scale {
            arguments.push(("depth-scale", typst_float(self.depth_scale)));
        }
        push_unless(&mut arguments, "seed", self.seed, seed);
        push_unless(&mut arguments, "epochs", self.epochs, schedule.epochs);
        if self.solver_step() != step {
            arguments.push(("step", typst_float(self.solver_step())));
        }
        if self.cool != schedule.cool {
            arguments.push(("cool", typst_float(self.cool)));
        }
        if self.flattening_end != flattening_end {
            arguments.push(("flattening-end", typst_float(self.flattening_end)));
        }
        push_centering(&mut arguments);
        arguments
    }

    fn check(&self) -> Result<()> {
        self.springs().check()?;
        check_multipliers(&[("3D depth", self.depth_scale, true)])?;
        check_number("step", self.step, (0.0, false), MAX_STEP)?;
        check_number("cool", self.cool, (0.0, false), 1.0)?;
        check_number("flattening end", self.flattening_end, (0.0, true), 1.0)?;
        check_count("iterations", self.iterations, 1, MAX_ITERATIONS)?;
        check_count("epochs", self.epochs, 1, MAX_ITERATIONS / self.iterations)
    }
}

/// How the annealing solver searches the force energy.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub(crate) enum AnnealMethod {
    /// Metropolis hops between relaxed basins, `layout-algo: "anneal"`.
    #[default]
    BasinHopping,
    /// Annealed Langevin FIRE with a Metropolis gate on crossings,
    /// `layout-algo: "stochastic-fire"`.
    StochasticFire,
}

impl AnnealMethod {
    /// The `layout-algo` that runs the method.
    fn algorithm(self) -> &'static str {
        match self {
            Self::BasinHopping => "anneal",
            Self::StochasticFire => "stochastic-fire",
        }
    }
}

/// Annealing settings: the force solver's unified multipliers, the search
/// method, its temperature and the energy of a crossing. The schedule spreads
/// [`ANNEAL_EPOCHS`] cooling epochs over the iterations, so both methods cool
/// alike whatever their budget.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct AnnealOptions {
    method: AnnealMethod,
    /// Hops of basin hopping, or steps per epoch of stochastic FIRE.
    iterations: usize,
    spacing: f64,
    external_length: f64,
    attraction: f64,
    spread: f64,
    pull: f64,
    edge_clearance: f64,
    edge_repulsion: f64,
    /// Starting temperature, in squared natural lengths.
    temp: f64,
    /// Energy of one crossing, in squared natural lengths.
    crossing_penalty: f64,
    seed: u64,
}

impl Default for AnnealOptions {
    fn default() -> Self {
        let LayoutConfig {
            temp, seed, spring, ..
        } = LayoutConfig::default();
        Self {
            method: AnnealMethod::default(),
            iterations: ANNEAL_ITERATIONS,
            spacing: 1.0,
            external_length: 1.0,
            attraction: 1.0,
            spread: 1.0,
            pull: 1.0,
            edge_clearance: 1.0,
            edge_repulsion: 1.0,
            temp,
            crossing_penalty: spring.crossing_penalty,
            seed,
        }
    }
}

impl AnnealOptions {
    fn springs(&self) -> Springs {
        Springs {
            spacing: self.spacing,
            external_length: self.external_length,
            attraction: self.attraction,
            spread: self.spread,
            pull: self.pull,
            edge_clearance: self.edge_clearance,
            edge_repulsion: self.edge_repulsion,
        }
    }

    /// The force step of stochastic FIRE, as the force solver's; basin
    /// hopping kicks by Linnest's default step instead.
    fn fire_step(&self) -> Option<f64> {
        (self.method == AnnealMethod::StochasticFire)
            .then(|| self.springs().solver_step(FORCE_STEP))
    }

    /// Linnest's options for the method, resolved as its `layout` resolves the
    /// unified arguments.
    fn layout_options(&self) -> Value {
        let mut options = self.springs().layout_options(self.method.algorithm());
        options.extend([
            ("steps".to_owned(), json!(self.iterations)),
            ("epochs".to_owned(), json!(ANNEAL_EPOCHS)),
            ("seed".to_owned(), json!(self.seed)),
            ("temp".to_owned(), json!(self.temp)),
            ("crossing-penalty".to_owned(), json!(self.crossing_penalty)),
        ]);
        if let Some(step) = self.fire_step() {
            options.insert("step".to_owned(), json!(step));
        }
        Value::Object(options)
    }

    fn typst_arguments(&self) -> Arguments {
        let LayoutConfig {
            seed,
            step,
            temp,
            spring,
            schedule,
            ..
        } = LayoutConfig::default();
        let mut arguments = self.springs().typst_arguments(self.method.algorithm());
        push_unless(
            &mut arguments,
            "iterations",
            self.iterations,
            schedule.steps,
        );
        push_unless(&mut arguments, "epochs", ANNEAL_EPOCHS, schedule.epochs);
        if self.temp != temp {
            arguments.push(("temp", typst_float(self.temp)));
        }
        if self.crossing_penalty != spring.crossing_penalty {
            arguments.push(("crossing-penalty", typst_float(self.crossing_penalty)));
        }
        push_unless(&mut arguments, "seed", self.seed, seed);
        if let Some(fire_step) = self.fire_step().filter(|&fire_step| fire_step != step) {
            arguments.push(("step", typst_float(fire_step)));
        }
        push_centering(&mut arguments);
        arguments
    }

    fn check(&self) -> Result<()> {
        self.springs().check()?;
        check_number("temperature", self.temp, (0.0, true), MAX_TEMPERATURE)?;
        check_number(
            "crossing penalty",
            self.crossing_penalty,
            (0.0, true),
            MAX_CROSSING_PENALTY,
        )?;
        match self.method {
            AnnealMethod::BasinHopping => check_count("hops", self.iterations, 1, MAX_HOPS),
            AnnealMethod::StochasticFire => check_count(
                "iterations",
                self.iterations,
                1,
                MAX_ITERATIONS / ANNEAL_EPOCHS,
            ),
        }
    }

    /// Most steps spent unfolding the start; see [`unfold`]. Basin hopping
    /// starts from a relaxed planar basin.
    fn unfold_limit(&self) -> usize {
        match self.method {
            AnnealMethod::BasinHopping => 0,
            AnnealMethod::StochasticFire => UNFOLD_LIMIT.min(self.iterations * ANNEAL_EPOCHS / 2),
        }
    }
}

/// Which way the ranks of a layered layout advance.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub(crate) enum Direction {
    #[default]
    Down,
    Right,
}

/// Layered settings: the unified spacing, which scales the distances between
/// neighbors and between ranks, and the ratio of the second to the first.
#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct LayeredOptions {
    direction: Direction,
    spacing: f64,
    rank_stretch: f64,
}

impl Default for LayeredOptions {
    fn default() -> Self {
        Self {
            direction: Direction::Down,
            spacing: 1.0,
            rank_stretch: 1.0,
        }
    }
}

impl LayeredOptions {
    /// The rank distance before `spacing` scales it, as a document writes it.
    /// Rounded to nine decimals, so that a document reads `2.4` and not the
    /// `2.4000000000000004` of the bare product, and the live view uses that
    /// same value.
    fn rank_spacing(&self) -> f64 {
        (LAYERED_RANK_SPACING * self.rank_stretch * 1e9).round() / 1e9
    }

    fn layout_options(&self) -> Value {
        json!({
            "layout-algo": "dot",
            "layout-direction": self.direction,
            // Typst's `layout` scales its own length and both distances alike.
            "length-scale": TYPST_LENGTH_SCALE * self.spacing,
            "tree-dx": LayoutConfig::default().tree_dx * self.spacing,
            "tree-dy": self.rank_spacing() * self.spacing,
        })
    }

    fn typst_arguments(&self) -> Arguments {
        let direction = match self.direction {
            Direction::Down => "down",
            Direction::Right => "right",
        };
        let mut arguments = vec![("algorithm", "\"dot\"".to_owned())];
        push_multiplier(&mut arguments, "spacing", self.spacing);
        arguments.push(("layout-direction", format!("\"{direction}\"")));
        // Linnest's `layout` puts ranks closer by default.
        arguments.push(("tree-dy", typst_float(self.rank_spacing())));
        arguments
    }

    fn check(&self) -> Result<()> {
        check_multipliers(&[
            ("spacing", self.spacing, false),
            ("rank ratio", self.rank_stretch, false),
        ])
    }
}

/// The settings of the selected solver.
#[derive(Clone, Debug)]
enum SolverOptions {
    Impred(ImpredOptions),
    Force(ForceOptions),
    Anneal(AnnealOptions),
    Layered(LayeredOptions),
}

impl SolverOptions {
    fn parse(kind: SolverKind, options: &Map<String, Value>) -> Result<Self> {
        let options = Value::Object(options.clone());
        let options = match kind {
            SolverKind::Impred => serde_json::from_value(options).map(Self::Impred),
            SolverKind::Force => serde_json::from_value(options).map(Self::Force),
            SolverKind::Anneal => serde_json::from_value(options).map(Self::Anneal),
            SolverKind::Layered => serde_json::from_value(options).map(Self::Layered),
        }
        .map_err(PlaygroundError::Settings)?;
        match &options {
            Self::Impred(options) => options.check()?,
            Self::Force(options) => options.check()?,
            Self::Anneal(options) => options.check()?,
            Self::Layered(options) => options.check()?,
        }
        Ok(options)
    }

    fn kind(&self) -> SolverKind {
        match self {
            Self::Impred(_) => SolverKind::Impred,
            Self::Force(_) => SolverKind::Force,
            Self::Anneal(_) => SolverKind::Anneal,
            Self::Layered(_) => SolverKind::Layered,
        }
    }

    /// The same settings under the option names Linnest's solvers read.
    fn layout_options(&self) -> Value {
        match self {
            Self::Impred(options) => options.layout_options(),
            Self::Force(options) => options.layout_options(),
            Self::Anneal(options) => options.layout_options(),
            Self::Layered(options) => options.layout_options(),
        }
    }

    /// The same settings as arguments of Linnest's Typst `layout`, without
    /// those it assumes anyway.
    fn typst_arguments(&self) -> Arguments {
        match self {
            Self::Impred(options) => options.typst_arguments(),
            Self::Force(options) => options.typst_arguments(),
            Self::Anneal(options) => options.typst_arguments(),
            Self::Layered(options) => options.typst_arguments(),
        }
    }
}

/// Everything the browser sends to open a drawing.
#[derive(Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    dot: String,
    /// Which graph of a source with several to draw, counted from 0. Past the
    /// last one, the last one is drawn.
    #[serde(default)]
    graph: usize,
    #[serde(default)]
    solver: SolverKind,
    #[serde(default)]
    options: Map<String, Value>,
    /// Vertices pinned in the previous drawing of this graph, which a new
    /// solver or new settings keep where they are.
    #[serde(default)]
    pins: Vec<Pin>,
    /// Extra DOT attributes of edges, by edge index, as if the source gave
    /// them: a `cut` and a longer `spring-length`, for example, open a cut.
    #[serde(default)]
    edge_attributes: BTreeMap<usize, BTreeMap<String, String>>,
    /// The geometry of an earlier frame of the same graph, which the solver
    /// continues from, warm, instead of laying the graph out again.
    #[serde(default)]
    start: Option<Start>,
}

/// Where a drawing starts: the vertex positions and edge handles of an earlier
/// frame of the same graph, as its `nodes` and `edges` list them.
#[derive(Clone, Debug, Deserialize)]
#[serde(deny_unknown_fields)]
struct Start {
    nodes: Vec<[f64; 2]>,
    edges: Vec<[f64; 2]>,
}

impl Start {
    /// Place the graph at this geometry, each route running straight through
    /// its edge handle, so that the next solver continues from it.
    fn seed(&self, graph: &mut TypstGraph) -> Result<()> {
        if self.nodes.len() != graph.node_bound() || self.edges.len() != graph.n_edges() {
            return Err(PlaygroundError::Start(
                "it needs one position for every vertex and edge",
            ));
        }
        if !(self.nodes.iter().chain(&self.edges))
            .flatten()
            .all(|value| value.is_finite())
        {
            return Err(PlaygroundError::Start("its positions must be finite"));
        }
        // Frames show shifted positions; the graph stores them unshifted. A
        // fixed axis stays where the source puts it, whatever the start says.
        let place = |[x, y]: [f64; 2],
                     source: Point2<f64>,
                     constraints: &PointConstraint,
                     shift: Option<Vector2<f64>>| {
            let start = Point2::new(x, y) - shift.unwrap_or_else(Vector2::zero);
            let axis = |constraint: &Constraint, fixed: f64, start: f64| match constraint {
                Constraint::Fixed => fixed,
                Constraint::Free | Constraint::Grouped(..) => start,
            };
            Point2::new(
                axis(&constraints.x, source.x, start.x),
                axis(&constraints.y, source.y, start.y),
            )
        };
        let nodes = graph.new_nodevec(|node, _, data| {
            place(self.nodes[node.0], data.pos, &data.constraints, data.shift)
        });
        let edges = graph.new_edgevec(|data, edge, _| {
            place(self.edges[edge.0], data.pos, &data.constraints, data.shift)
        });
        let routes = graph.new_hedgevec(|_, _| Vec::new());
        graph.update_positions(nodes, edges, routes, None, None);
        graph.layout_initialized = true;
        Ok(())
    }
}

/// A vertex the reader pinned, at its displayed strip position.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct Pin {
    node: usize,
    /// The vertex's name when it was pinned. If an edited source gives the index
    /// to another vertex, the pin lapses.
    #[serde(default)]
    name: Option<String>,
    pos: [f64; 2],
}

enum Solver {
    Impred(Box<ImpredStream>),
    /// The force and annealing solvers.
    Steered(Box<SteeredLayoutStream>),
    /// Layered layouts are finished as soon as they exist.
    Layered(Direction),
}

/// How far the solver got, as reported with every frame.
#[derive(Clone, Copy)]
struct Progress {
    iteration: usize,
    done: bool,
    max_movement: f64,
}

/// A final-state cut: the propagators sharing one `cut` attribute.
#[derive(Clone, Debug, Serialize)]
struct Cut {
    name: String,
    edges: Vec<usize>,
    /// The cut separates the incoming from the outgoing states, so its flag has
    /// a side to point to.
    oriented: bool,
    /// The vertices of the outgoing state an oriented cut leaves, which its
    /// flag flies toward.
    #[serde(skip)]
    final_state: Vec<usize>,
}

/// A graph of the DOT source, as the graph switcher lists it.
#[derive(Clone, Debug, PartialEq, Eq, Serialize)]
pub(crate) struct GraphInfo {
    index: usize,
    /// The graph's DOT name, if it has one.
    name: Option<String>,
    nodes: usize,
    edges: usize,
}

impl GraphInfo {
    fn new(
        index: usize,
        global: &GlobalData,
        graph: &HedgeGraph<DotEdgeData, DotVertexData, DotHedgeData>,
    ) -> Self {
        let name = global.name.trim().trim_matches('"').trim();
        Self {
            index,
            name: (!name.is_empty()).then(|| name.to_owned()),
            nodes: graph.n_live(),
            edges: graph.n_edges(),
        }
    }
}

/// Every graph of a DOT source, and the one a drawing shows.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize)]
pub(crate) struct Outline {
    graph_index: usize,
    graphs: Vec<GraphInfo>,
}

impl Outline {
    /// The graphs of `dot`, read whole, and the one of them that `graph`
    /// selects, the last one if `graph` is past it.
    fn read(dot: &str, graph: usize) -> Result<Self> {
        let set = DotGraphSet::from_string(dot)?;
        let last = set
            .set
            .len()
            .checked_sub(1)
            .ok_or(PlaygroundError::NoGraph)?;
        let graphs = (set.set.iter().zip(&set.global_data).enumerate())
            .map(|(index, (graph, global))| GraphInfo::new(index, global, graph))
            .collect();
        Ok(Self {
            graph_index: graph.min(last),
            graphs,
        })
    }

    /// The graphs of the source in a drawing `request`, even if the drawing
    /// itself fails, so that the reader can still switch to another graph.
    pub(crate) fn of_request(request: &[u8]) -> Option<Self> {
        let request: Request = serde_json::from_slice(request).ok()?;
        Self::read(&request.dot, request.graph).ok()
    }
}

/// The DOT source of the graph that `graph` selects in `dot`, and the outline
/// of all its graphs. The graph keeps its source as typed, comments included;
/// of a source with several, only its own text is kept.
fn select_graph(dot: String, graph: usize) -> Result<(String, Outline)> {
    let outline = Outline::read(&dot, graph)?;
    if outline.graphs.len() == 1 {
        return Ok((dot, outline));
    }
    let selected = (parser::graph_sources(&dot).map_err(HedgeParseError::from)?)
        .get(outline.graph_index)
        .map(|&source| source.to_owned())
        .expect("the outline selects one of the graphs of the source");
    Ok((selected, outline))
}

/// One live drawing.
pub(crate) struct Playground {
    /// The DOT source of the drawn graph alone, without the other graphs of a
    /// source that has several.
    dot: String,
    /// The graphs of the source, and which of them is drawn.
    outline: Outline,
    /// Solver settings under the option names Linnest's solvers read.
    layout: Value,
    /// The settings as the request gave them, to solve the same graph again.
    options: SolverOptions,
    /// The same settings as arguments of Linnest's Typst `layout`.
    arguments: Arguments,
    solver: Solver,
    progress: Progress,
    /// Current geometry in solver coordinates; the strip of a cross section.
    strip: Laid,
    scene: Scene,
    typeset: Typeset,
    nodes: Vec<NodeStyle>,
    edges: Vec<EdgeStyle>,
    /// Vertices the DOT source pins, including those that can be released.
    authored: Vec<bool>,
    /// Vertices held at exactly their position in the DOT source.
    fixed: Vec<bool>,
    pinned: Vec<bool>,
    dragging: bool,
    /// The reader moved, pinned, released or reheated something, here or in
    /// the drawing whose pins this one took over, so a fresh solve may no longer
    /// reproduce it.
    interacted: bool,
    /// Incoming and outgoing copies of each initial-state leg.
    seams: Vec<[usize; 2]>,
    cuts: Vec<Cut>,
    /// Position between the flat strip (0) and the closed annulus (1).
    roll: f64,
    transform: Option<AnnulusTransform>,
}

/// A vertex as the live stage draws it. Lengths are layout units.
#[derive(Debug, Serialize)]
struct NodeInfo<'a> {
    name: &'a str,
    label: Option<LabelInfo<'a>>,
    shape: &'static str,
    half_size: [f64; 2],
    fill: &'a str,
    /// `fill` is the author's own color, which no theme changes.
    literal_fill: bool,
    stroke: &'a str,
    stroke_width: f64,
    pinned: bool,
    /// Pinned by the DOT source, so it can be neither dragged nor unpinned.
    fixed: bool,
}

/// An edge as the live stage draws it. Lengths are layout units.
#[derive(Debug, Serialize)]
struct EdgeInfo<'a> {
    index: usize,
    source: Option<usize>,
    sink: Option<usize>,
    label: Option<LabelInfo<'a>>,
    color: &'a str,
    stroke_width: f64,
    stroke_pattern: &'static str,
    dash: Option<[f64; 2]>,
    directed: bool,
    is_dangling: bool,
    /// The leg this one is glued to across the initial-state seam.
    seam_pair: Option<usize>,
}

/// Label text with its MathML fragment and estimated size in layout units.
#[derive(Debug, Serialize)]
struct LabelInfo<'a> {
    text: &'a str,
    mathml: &'a str,
    ink: Option<&'static str>,
    size: [f64; 2],
}

/// What the browser needs once per drawing.
#[derive(Debug, Serialize)]
pub(crate) struct Description<'a> {
    solver: SolverKind,
    nodes: Vec<NodeInfo<'a>>,
    edges: Vec<EdgeInfo<'a>>,
    supports_drag: bool,
    supports_annulus: bool,
    seams: &'a [[usize; 2]],
    cuts: &'a [Cut],
    annulus_radii: Option<[f64; 2]>,
    #[serde(flatten)]
    outline: &'a Outline,
}

/// The presets, solver defaults and stylesheet shared with the page.
pub(crate) fn catalog() -> Value {
    json!({
        "presets": PRESETS,
        "defaults": {
            "impred": ImpredOptions::default(),
            "force": ForceOptions::default(),
            "anneal": AnnealOptions::default(),
            "layered": LayeredOptions::default(),
        },
        "stylesheet": style::stylesheet(),
        "svg_class": style::SVG_CLASS,
    })
}

impl Playground {
    /// Open a drawing from `{"dot", "graph", "solver", "options", "pins"}` JSON.
    ///
    /// # Errors
    /// Returns the first problem with the request, the DOT source or the layout.
    pub(crate) fn from_json(request: &[u8]) -> Result<Self> {
        let request: Request = serde_json::from_slice(request).map_err(PlaygroundError::Request)?;
        let options = SolverOptions::parse(request.solver, &request.options)?;
        let (dot, outline) = select_graph(request.dot, request.graph)?;
        let dot = with_edge_attributes(dot, &request.edge_attributes)?;
        Ok(Self {
            outline,
            ..Self::new(dot, options, &request.pins, request.start.as_ref())?
        })
    }

    fn new(
        dot: String,
        options: SolverOptions,
        pins: &[Pin],
        start: Option<&Start>,
    ) -> Result<Self> {
        let mut parsed = parse_dot(&dot)?;
        let outline = Outline {
            graph_index: 0,
            graphs: vec![GraphInfo::new(0, &parsed.global_data, &parsed.graph)],
        };
        let seams = seam_pairs(&parsed);
        glue_seams(&mut parsed, &seams);
        let mut layout = options.layout_options();
        if let SolverOptions::Layered(options) = &options {
            layout["layout-roots"] = json!(order::dependency_order(&parsed));
            order::point_legs_onward(&mut parsed, options.direction);
        }
        let config: LayoutConfig =
            serde_json::from_value(layout.clone()).map_err(PlaygroundError::Settings)?;
        let mut graph = TypstGraph::from_dot_with_layout_config(parsed, config);
        graph.validate_layout()?;

        let mut records = graph.node_records()?;
        let edge_records = graph.edge_records()?;
        let mut pages = Vec::new();
        let nodes: Vec<_> = records
            .iter()
            .map(|node| style::node(node, &mut pages))
            .collect();
        let edges: Vec<_> = edge_records
            .iter()
            .map(|edge| style::edge(edge, &mut pages))
            .collect();
        let states = state_vertices(&edge_records, &seams);
        let cuts = final_state_cuts(&edge_records, &states, records.len());
        let scene = scene(&nodes, &edges, pages, &cuts, &seams, rooted(&states));
        let typeset = typeset(&scene, &nodes)?;
        let authored = (0..records.len())
            .map(|node| {
                let constraints = &graph[NodeIndex(node)].constraints;
                [&constraints.x, &constraints.y]
                    .into_iter()
                    .all(|constraint| matches!(constraint, Constraint::Fixed))
            })
            .collect::<Vec<_>>();
        // Every solver reserves the drawn boxes and labels, and labels avoid
        // them. A Typst document reserves exactly these sizes too.
        for (node, record) in records.iter_mut().enumerate() {
            for (key, value) in node_extent(&nodes[node], &typeset) {
                graph.graph[NodeIndex(node)]
                    .statements
                    .insert(key.to_owned(), value.clone());
                record.statements.insert(key.to_owned(), value);
            }
        }
        for (edge, style) in edges.iter().enumerate() {
            for (key, value) in label_extent(style, &typeset).into_iter().flatten() {
                graph.graph[EdgeIndex(edge)]
                    .statements
                    .insert(key.to_owned(), value);
            }
        }
        // Pins of a vertex that the source now fixes, or that another vertex
        // took the place of, lapse.
        let pins: Vec<_> = pins
            .iter()
            .filter(|pin| {
                let [x, y] = pin.pos;
                let record = records.get(pin.node);
                record.is_some_and(|record| {
                    !authored[pin.node]
                        && x.is_finite()
                        && y.is_finite()
                        && pin
                            .name
                            .as_ref()
                            .is_none_or(|name| record.name.as_ref() == Some(name))
                })
            })
            .map(|pin| (pin.node, pin.pos))
            .collect();
        if let Some(start) = start {
            if let SolverOptions::Layered(_) = options {
                return Err(PlaygroundError::Start(
                    "layered layouts are solved in one step",
                ));
            }
            start.seed(&mut graph)?;
        }

        let mut strip = Laid {
            carriers: vec![Vec::new(); edge_records.len()],
            nodes: records,
            edges: edge_records,
        };
        let mut fixed = authored.clone();
        let mut pinned = vec![false; nodes.len()];
        let (solver, frame) = match &options {
            SolverOptions::Impred(_) => {
                let mut stream = pins::open_impred(graph, &layout, &mut fixed, &mut pinned, &pins)?;
                if start.is_some() {
                    stream.reheat(WARM_START);
                }
                let frame = stream.frame();
                (Solver::Impred(Box::new(stream)), Some(frame))
            }
            SolverOptions::Force(_) | SolverOptions::Anneal(_) => {
                // A start continues exactly where it is, already on the plane.
                let mut stream = if start.is_some() {
                    SteeredLayoutStream::from_warm_graph(graph, WARM_START)?
                } else {
                    SteeredLayoutStream::from_graph(graph)?
                };
                pins::hold_steered(&mut stream, &mut pinned, &pins)?;
                let free: Vec<_> = (fixed.iter().zip(&pinned))
                    .map(|(fixed, pinned)| !fixed && !pinned)
                    .collect();
                let limit = match &options {
                    _ if start.is_some() => 0,
                    SolverOptions::Force(options) => {
                        UNFOLD_LIMIT.min(options.iterations * options.epochs / 2)
                    }
                    SolverOptions::Anneal(options) => options.unfold_limit(),
                    SolverOptions::Impred(_) | SolverOptions::Layered(_) => {
                        unreachable!("only force and annealing layouts are steered")
                    }
                };
                let frame = unfold(&mut stream, &free, limit);
                (Solver::Steered(Box::new(stream)), Some(frame))
            }
            SolverOptions::Layered(LayeredOptions { direction, .. }) => {
                let options = layout
                    .as_object()
                    .expect("layout options are written as an object");
                let laid = Laid::layered(&mut graph, options, None)?;
                strip.nodes = laid.nodes;
                strip.edges = laid.edges;
                strip.carriers = laid.carriers;
                (Solver::Layered(*direction), None)
            }
        };
        let mut playground = Self {
            outline,
            dot,
            layout,
            arguments: options.typst_arguments(),
            options,
            solver,
            progress: Progress {
                iteration: 0,
                done: true,
                max_movement: 0.0,
            },
            pinned,
            strip,
            scene,
            typeset,
            nodes,
            edges,
            authored,
            fixed,
            dragging: false,
            interacted: !pins.is_empty() || start.is_some(),
            seams,
            cuts,
            roll: 0.0,
            transform: None,
        };
        if let Some(frame) = frame {
            playground.accept(frame)?;
        }
        Ok(playground)
    }

    /// The vertices pinned here, at their displayed strip positions, for a new
    /// drawing of the same graph to keep.
    pub(crate) fn pins(&self) -> Vec<Pin> {
        (0..self.nodes.len())
            .filter(|&node| self.pinned[node])
            .map(|node| Pin {
                node,
                name: self.strip.nodes[node].name.clone(),
                pos: self.strip.node(node),
            })
            .collect()
    }

    /// Copy a solver frame into the drawing.
    fn accept(&mut self, frame: LayoutFrame) -> Result<()> {
        let finite = |point: &TypstPoint| point.x.is_finite() && point.y.is_finite();
        if !frame
            .nodes
            .iter()
            .chain(&frame.edges)
            .chain(frame.paths.iter().flatten())
            .all(finite)
        {
            return Err(PlaygroundError::Layout(
                "the layout diverged; try a smaller step or the default settings".to_owned(),
            ));
        }
        self.progress = Progress {
            iteration: frame.iteration,
            done: frame.done,
            max_movement: frame.max_movement,
        };
        for (node, point) in self.strip.nodes.iter_mut().zip(frame.nodes) {
            node.pos = Some(point);
        }
        for (edge, point) in self.strip.edges.iter_mut().zip(frame.edges) {
            edge.pos = Some(point);
        }
        for (carrier, path) in self.strip.carriers.iter_mut().zip(frame.paths) {
            *carrier = path.into_iter().map(|point| [point.x, point.y]).collect();
        }
        Ok(())
    }

    /// Everything about the drawing that does not change between frames.
    pub(crate) fn describe(&self) -> Description<'_> {
        Description {
            solver: self.options.kind(),
            nodes: self
                .strip
                .nodes
                .iter()
                .zip(&self.nodes)
                .enumerate()
                .map(|(index, (record, node))| {
                    let (width, height) = node.drawing.size(&self.typeset);
                    NodeInfo {
                        name: record.name.as_deref().unwrap_or_default(),
                        label: self.label_info(&node.label, node.drawing.label),
                        shape: node.shape,
                        half_size: [width, height],
                        fill: &node.drawing.fill,
                        literal_fill: node.drawing.literal_fill,
                        stroke: &node.drawing.stroke.paint,
                        stroke_width: node.drawing.stroke.width / UNIT,
                        pinned: self.fixed[index] || self.pinned[index],
                        fixed: self.fixed[index],
                    }
                })
                .collect(),
            edges: self
                .strip
                .edges
                .iter()
                .zip(&self.edges)
                .map(|(record, edge)| self.edge_info(record.edge, edge))
                .collect(),
            supports_drag: matches!(self.solver, Solver::Impred(_) | Solver::Steered(_)),
            supports_annulus: self.annulus().is_some(),
            seams: &self.seams,
            cuts: &self.cuts,
            outline: &self.outline,
            annulus_radii: self
                .annulus()
                .map(|annulus| [annulus.options.r_in, annulus.options.r_out]),
        }
    }

    fn edge_info<'a>(&'a self, index: usize, edge: &'a EdgeStyle) -> EdgeInfo<'a> {
        let record = &self.strip.edges[index];
        let (source, sink) = (
            record.source.as_ref().map(|end| end.node),
            record.sink.as_ref().map(|end| end.node),
        );
        EdgeInfo {
            index,
            source,
            sink,
            label: self.label_info(&edge.label, edge.drawing.label),
            color: &edge.drawing.stroke.paint,
            stroke_width: edge.drawing.stroke.width / UNIT,
            stroke_pattern: edge.kind.name(),
            dash: live::dash_units(&edge.drawing.stroke),
            directed: edge.drawing.flow.is_some(),
            is_dangling: source.is_none() || sink.is_none(),
            seam_pair: self.seams.iter().find_map(|&[left, right]| {
                (left == index)
                    .then_some(right)
                    .or((right == index).then_some(left))
            }),
        }
    }

    fn label_info<'a>(
        &self,
        label: &'a Option<Label>,
        page: Option<usize>,
    ) -> Option<LabelInfo<'a>> {
        let (label, page) = (label.as_ref()?, page?);
        let metrics = self.typeset.pages[page].metrics;
        Some(LabelInfo {
            text: label.text.trim_matches('$'),
            mathml: &label.source.mathml,
            ink: label.ink,
            size: [metrics.width / UNIT, metrics.height / UNIT],
        })
    }

    /// The annulus this drawing can roll into: only strips with a glued
    /// initial-state seam have one.
    fn annulus(&self) -> Option<&AnnulusOverlay> {
        self.scene.overlays.annulus.as_ref()
    }

    /// Whether further steps would change nothing. The interactive solvers answer
    /// for themselves: reheating and dragging resume a finished layout between
    /// two steps.
    fn done(&self) -> bool {
        match &self.solver {
            // It has no forces, and so no iterations, without edges.
            Solver::Impred(stream) => stream.done() || self.strip.edges.is_empty(),
            Solver::Steered(stream) => stream.done(),
            Solver::Layered(_) => self.progress.done,
        }
    }

    /// Draw the current geometry without advancing the solver.
    ///
    /// # Errors
    /// Fails if the geometry cannot be drawn.
    pub(crate) fn frame(&mut self) -> Result<Frame> {
        let settling = self.follow_transform()?;
        View::new(self)?.frame(settling)
    }

    /// Advance the solver and draw the result.
    ///
    /// # Errors
    /// Fails if the solver breaks down or its result cannot be drawn.
    pub(crate) fn step(&mut self, iterations: usize) -> Result<Frame> {
        self.advance(iterations)?;
        self.frame()
    }

    /// Advance the solver without drawing.
    fn advance(&mut self, iterations: usize) -> Result<()> {
        let frame = match &mut self.solver {
            Solver::Impred(stream) => Some(stream.step(iterations)?),
            Solver::Steered(stream) => Some(stream.step(iterations)),
            Solver::Layered(_) => None,
        };
        match frame {
            Some(frame) => self.accept(frame),
            None => Ok(()),
        }
    }

    /// Let go of any drag and run the solver to the end of its schedule.
    ///
    /// # Errors
    /// Fails if the solver breaks down.
    fn run_to_end(&mut self) -> Result<()> {
        self.clear_drag();
        // Validated settings bound every schedule; the limit only guards it.
        for _ in 0..=MAX_ITERATIONS / RUN_BATCH {
            if self.done() {
                break;
            }
            self.advance(RUN_BATCH)?;
        }
        Ok(())
    }

    /// Roll the strip a fraction of the way into its annulus. Graphs without an
    /// initial-state seam stay flat.
    pub(crate) fn set_roll(&mut self, roll: f64) {
        if self.annulus().is_some() && roll.is_finite() {
            self.roll = roll.clamp(0.0, 1.0);
        }
    }

    /// Keep the annulus fitted to the strip. It holds still during a drag, so
    /// the point under the pointer does not move its own coordinate system.
    /// Returns whether the fit is still catching up.
    fn follow_transform(&mut self) -> Result<bool> {
        let Some(annulus) = self
            .scene
            .overlays
            .annulus
            .as_ref()
            .filter(|_| self.roll > 0.0)
        else {
            self.transform = None;
            return Ok(false);
        };
        let target = svg_overlays::resolve_annulus(&self.strip, annulus)?;
        let Some(current) = &mut self.transform else {
            self.transform = Some(target);
            return Ok(false);
        };
        if self.dragging {
            return Ok(false);
        }
        let [mut left, mut right] = current.seam_xs();
        let [target_left, target_right] = target.seam_xs();
        let mut distance = 0.0_f64;
        for (value, goal) in [
            (&mut current.bounds.bottom, target.bounds.bottom),
            (&mut current.bounds.top, target.bounds.top),
            (&mut current.x_core_left, target.x_core_left),
            (&mut current.x_core_right, target.x_core_right),
            (&mut left, target_left),
            (&mut right, target_right),
        ] {
            if (goal - *value).abs() > FOLLOWED {
                *value += FOLLOW_RATE * (goal - *value);
                distance = distance.max((goal - *value).abs());
            } else {
                *value = goal;
            }
        }
        current.x_left = left;
        current.bounds.left = current.stretch_x(left);
        current.bounds.right = current.stretch_x(right);
        Ok(distance > FOLLOWED)
    }

    /// The strip point under a displayed point.
    fn unroll(&self, shown: [f64; 2]) -> [f64; 2] {
        self.transform.as_ref().map_or(shown, |transform| {
            roll::Roll::new(transform, self.roll).unroll(shown)
        })
    }

    /// Pull a vertex toward a displayed point on the following steps.
    pub(crate) fn drag_node(&mut self, node: usize, shown: [f64; 2]) {
        let [x, y] = self.unroll(shown);
        match &mut self.solver {
            Solver::Impred(stream) => stream.set_drag(node, x, y),
            Solver::Steered(stream) => stream.set_drag_node(node, x, y),
            Solver::Layered(_) => return,
        }
        self.dragging = true;
        self.interacted = true;
    }

    /// Pull an edge's middle, or a dangling edge's tip, toward a displayed point.
    pub(crate) fn drag_edge(&mut self, edge: usize, shown: [f64; 2]) {
        let [x, y] = self.unroll(shown);
        match &mut self.solver {
            Solver::Impred(stream) => stream.set_drag_edge(edge, x, y),
            Solver::Steered(stream) => stream.set_drag_edge(edge, x, y),
            Solver::Layered(_) => return,
        }
        self.dragging = true;
        self.interacted = true;
    }

    /// Pull both copies of an initial-state leg to the height of a displayed point.
    pub(crate) fn drag_seam_pair(&mut self, left: usize, right: usize, shown: [f64; 2]) {
        let [_, y] = self.unroll(shown);
        let edges = self.edges.len();
        if left >= edges || right >= edges {
            return;
        }
        match &mut self.solver {
            Solver::Impred(stream) => stream.set_drag_seam_pair(left, right, y),
            Solver::Steered(stream) => stream.set_drag_seam_pair(left, right, y),
            Solver::Layered(_) => return,
        }
        self.dragging = true;
        self.interacted = true;
    }

    /// Let go of whatever is being dragged.
    pub(crate) fn clear_drag(&mut self) {
        match &mut self.solver {
            Solver::Impred(stream) => stream.clear_drag(),
            Solver::Steered(stream) => stream.clear_drag(),
            Solver::Layered(_) => {}
        }
        self.dragging = false;
    }

    /// Hold a vertex where it is, or release it into the layout, which resumes
    /// if it had finished.
    ///
    /// # Errors
    /// Fails for the layered solver, vertices fixed by the DOT source, and
    /// vertices that other coordinates are grouped with.
    pub(crate) fn set_pinned(&mut self, node: usize, pinned: bool) -> Result<()> {
        let fixed = self.fixed.get(node).copied().unwrap_or(false);
        match &mut self.solver {
            Solver::Layered(_) => {
                return Err(PlaygroundError::Layout(
                    "vertices can only be pinned with the ImPrEd, force and annealing solvers"
                        .to_owned(),
                ));
            }
            _ if fixed => {
                return Err(PlaygroundError::Layout(
                    "this vertex is pinned by its `pos` in the DOT source".to_owned(),
                ));
            }
            Solver::Impred(stream) => stream.set_pinned(node, pinned)?,
            Solver::Steered(stream) => stream.set_pinned(node, pinned)?,
        }
        self.interacted = true;
        if mem::replace(&mut self.pinned[node], pinned) && !pinned {
            self.resume();
        }
        Ok(())
    }

    /// Release every pinned vertex that the DOT source does not fix, resuming a
    /// finished layout.
    ///
    /// # Errors
    /// Fails if the solver cannot restore a vertex.
    pub(crate) fn clear_pins(&mut self) -> Result<()> {
        match &mut self.solver {
            Solver::Impred(stream) => stream.clear_pins()?,
            Solver::Steered(stream) => stream.clear_pins(),
            Solver::Layered(_) => {}
        }
        if self.pinned.contains(&true) {
            self.pinned.fill(false);
            self.resume();
        }
        Ok(())
    }

    /// Let released vertices drift back into a finished layout.
    fn resume(&mut self) {
        if self.done() {
            self.reheat(RELEASED);
        }
    }

    /// Resume the solver's cooling schedule at a fraction in `[0, 1)`. The force
    /// and annealing solvers resume on the plane, so a finished layout does not
    /// unfold again.
    pub(crate) fn reheat(&mut self, progress: f64) {
        match &mut self.solver {
            Solver::Impred(stream) => stream.reheat(progress),
            Solver::Steered(stream) => stream.reheat(progress),
            Solver::Layered(_) => return,
        }
        self.interacted = true;
    }
}

/// Statements reserving a vertex's drawn box in a layout, in layout units.
fn node_extent(node: &NodeStyle, typeset: &Typeset) -> [(&'static str, String); 2] {
    let (width, height) = node.drawing.size(typeset);
    [
        ("layout-width", (2.0 * width).to_string()),
        ("layout-height", (2.0 * height).to_string()),
    ]
}

/// Statements reserving an edge label's box in a layout, if it has one.
fn label_extent(edge: &EdgeStyle, typeset: &Typeset) -> Option<[(&'static str, String); 2]> {
    edge.label.as_ref()?;
    let metrics = typeset.pages[edge.drawing.label?].metrics;
    Some([
        ("label-width", (metrics.width / UNIT).to_string()),
        ("label-height", (metrics.height / UNIT).to_string()),
    ])
}

/// The first frame of a force layout. Its start puts the vertices on a line,
/// which the depth only lifts them off in projection after a few iterations:
/// run the same schedule until the `free` vertices spread across the plane, and
/// on while a start that nothing holds still speeds up, for at most `limit`
/// iterations. Each step of a start far from its shape moves the points by the
/// solver's movement clamp, and the view would show those steps as one jump.
fn unfold(stream: &mut SteeredLayoutStream, free: &[bool], limit: usize) -> LayoutFrame {
    let loose = free.len() >= 3 && free.iter().all(|&free| free);
    let mut frame = stream.step(0);
    let mut previous = 0.0;
    for _ in 0..limit {
        let speeding = loose
            && (frame.iteration == 0 || frame.max_movement > 0.0 && frame.max_movement >= previous);
        if frame.done || !speeding && !collinear(&frame.nodes, free) {
            break;
        }
        previous = frame.max_movement;
        frame = stream.step(1);
    }
    frame
}

/// Whether at least three `free` points lie close to one line through the axes.
fn collinear(points: &[TypstPoint], free: &[bool]) -> bool {
    let mut free = points
        .iter()
        .zip(free)
        .filter_map(|(point, &free)| free.then_some(point));
    let Some(first) = free.next() else {
        return false;
    };
    let (mut low, mut high, mut count) = ([first.x, first.y], [first.x, first.y], 1);
    for point in free {
        low = [low[0].min(point.x), low[1].min(point.y)];
        high = [high[0].max(point.x), high[1].max(point.y)];
        count += 1;
    }
    let [width, height] = [high[0] - low[0], high[1] - low[1]];
    count >= 3 && (width <= FLAT * height || height <= FLAT * width)
}

/// The DOT source with extra attributes on the edges they name, written out
/// again so that exports and fresh solves of the drawing see them too.
fn with_edge_attributes(
    dot: String,
    attributes: &BTreeMap<usize, BTreeMap<String, String>>,
) -> Result<String> {
    if attributes.is_empty() {
        return Ok(dot);
    }
    let mut graph = parse_dot(&dot)?;
    for (&edge, statements) in attributes {
        if edge >= graph.graph.n_edges() {
            return Err(PlaygroundError::UnknownEdge(edge));
        }
        let target = &mut graph.graph[EdgeIndex(edge)].statements;
        target.extend(
            statements
                .iter()
                .map(|(key, value)| (key.clone(), value.clone())),
        );
    }
    Ok(graph.debug_dot())
}

/// The graph of a drawing's own source, which holds only that graph (see
/// [`select_graph`]), if it is neither empty nor too large to lay out live.
fn parse_dot(dot: &str) -> Result<DotGraph> {
    let graph =
        (DotGraphSet::from_string(dot)?.into_iter().next()).ok_or(PlaygroundError::NoGraph)?;
    let elements = graph.graph.n_live() + graph.graph.n_edges();
    match elements {
        0 => Err(PlaygroundError::Empty),
        MAX_ELEMENTS.. => Err(PlaygroundError::TooLarge(elements)),
        _ => Ok(graph),
    }
}

/// Incoming and outgoing legs that share an `is_cut` value.
fn seam_pairs(graph: &DotGraph) -> Vec<[usize; 2]> {
    let mut groups: BTreeMap<&str, [Vec<usize>; 2]> = BTreeMap::new();
    for (pair, edge, data) in graph.graph.iter_edges() {
        let HedgePair::Unpaired { flow, .. } = pair else {
            continue;
        };
        if let Some(group) = data.data.statements.get("is_cut") {
            let side = usize::from(flow == Flow::Source);
            groups.entry(group.trim()).or_default()[side].push(edge.0);
        }
    }
    groups
        .into_values()
        .filter_map(
            |[incoming, outgoing]| match (&incoming[..], &outgoing[..]) {
                (&[left], &[right]) => Some([left, right]),
                _ => None,
            },
        )
        .collect()
}

/// Share the seam's X positions, and each pair's height, unless the author
/// already placed those legs.
///
/// A shared height only shows as one if both copies are shifted alike, so a
/// copy without a vertical `shift` takes its partner's. Where both have
/// different ones, the incoming copy's wins.
fn glue_seams(graph: &mut DotGraph, seams: &[[usize; 2]]) {
    for (row, pair) in seams.iter().enumerate() {
        let mut glued = true;
        for (&edge, side) in pair.iter().zip(["-left", "+right"]) {
            let statements = &mut graph.graph[EdgeIndex(edge)].statements;
            if statements.contains_key("pos") || statements.contains_key("pin") {
                glued = false;
            } else {
                statements.insert("pin".to_owned(), format!("x:@{side},y:@seam{row}"));
            }
        }
        let shifts = pair.map(|edge| shift(&graph.graph[EdgeIndex(edge)].statements));
        let [left, right] = shifts.map(|shift| shift[1]);
        if !glued || left == right {
            continue;
        }
        let height = if left != 0.0 { left } else { right };
        for (&edge, [x, _]) in pair.iter().zip(shifts) {
            let statements = &mut graph.graph[EdgeIndex(edge)].statements;
            statements.insert("shift".to_owned(), format!("{x},{height}"));
        }
    }
}

/// The offset a `shift` statement draws an element at, if it has one.
fn shift(statements: &BTreeMap<String, String>) -> [f64; 2] {
    let parsed = statements.get("shift").and_then(|shift| {
        let (x, y) = shift.trim_matches('"').split_once(',')?;
        Some([x.trim().parse().ok()?, y.trim().parse().ok()?])
    });
    parsed.unwrap_or_default()
}

/// The vertices of the incoming and of the outgoing states: those of the glued
/// legs of a cross section, or else those of the legs of an amplitude.
fn state_vertices(edges: &[TypstDotEdge], seams: &[[usize; 2]]) -> [Vec<usize>; 2] {
    if !seams.is_empty() {
        return [0, 1].map(|side| {
            (seams.iter())
                .filter_map(|pair| {
                    let leg = &edges[pair[side]];
                    leg.source
                        .as_ref()
                        .or(leg.sink.as_ref())
                        .map(|end| end.node)
                })
                .collect()
        });
    }
    [true, false].map(|incoming| {
        (edges.iter())
            .filter_map(|edge| match (&edge.source, &edge.sink) {
                (None, Some(sink)) if incoming => Some(sink.node),
                (Some(source), None) if !incoming => Some(source.node),
                _ => None,
            })
            .collect()
    })
}

/// Internal edges grouped by their `cut` attribute.
fn final_state_cuts(edges: &[TypstDotEdge], states: &[Vec<usize>; 2], nodes: usize) -> Vec<Cut> {
    let mut groups: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for edge in edges {
        if edge.source.is_some() && edge.sink.is_some() {
            if let Some(name) = edge.statements.get("cut") {
                groups.entry(name.trim()).or_default().push(edge.edge);
            }
        }
    }
    groups
        .into_iter()
        .filter(|(name, _)| !name.is_empty())
        .map(|(name, crossed)| {
            let final_state = final_state(edges, states, &crossed, nodes);
            Cut {
                name: name.to_owned(),
                oriented: !final_state.is_empty(),
                final_state,
                edges: crossed,
            }
        })
        .collect()
}

/// The vertices that the outgoing states reach without the `crossed` edges, if
/// those leave no way from an incoming state to an outgoing one; else none,
/// since any other set of edges has no left and right side.
fn final_state(
    edges: &[TypstDotEdge],
    [incoming, outgoing]: &[Vec<usize>; 2],
    crossed: &[usize],
    nodes: usize,
) -> Vec<usize> {
    let mut neighbors = vec![Vec::new(); nodes];
    for edge in edges.iter().filter(|edge| !crossed.contains(&edge.edge)) {
        if let (Some(source), Some(sink)) = (&edge.source, &edge.sink) {
            neighbors[source.node].push(sink.node);
            neighbors[sink.node].push(source.node);
        }
    }
    let reach = |from: &[usize]| {
        let mut reached = vec![false; nodes];
        let mut stack = from.to_vec();
        while let Some(node) = stack.pop() {
            if !mem::replace(&mut reached[node], true) {
                stack.extend(&neighbors[node]);
            }
        }
        reached
    };
    let initial = reach(incoming);
    if incoming.is_empty() || outgoing.is_empty() || outgoing.iter().any(|&node| initial[node]) {
        return Vec::new();
    }
    let reached = reach(outgoing);
    (0..nodes).filter(|&node| reached[node]).collect()
}

/// Whether the cuts of a drawing start at a root puncture, which only a drawing
/// without incoming and outgoing states has. Between states, a cut runs from
/// one side of the drawing to the other.
fn rooted(states: &[Vec<usize>; 2]) -> bool {
    states.iter().any(Vec::is_empty)
}

/// The strip's bottom rail becomes the inner circle, in both views.
fn annulus_overlay(seams: &[[usize; 2]]) -> AnnulusOverlay {
    AnnulusOverlay {
        options: AnnulusOptions {
            root: Some("bottom".to_owned()),
            ..AnnulusOptions::canonical_conformal(1.9, 6.4)
        },
        seam_pairs: seams.to_vec(),
        ..AnnulusOverlay::default()
    }
}

fn scene(
    nodes: &[NodeStyle],
    edges: &[EdgeStyle],
    pages: Vec<LabelSource>,
    cuts: &[Cut],
    seams: &[[usize; 2]],
    rooted: bool,
) -> Scene {
    let glued = !seams.is_empty();
    Scene {
        graph: TypstGraphSpec {
            name: None,
            data: None,
            statements: BTreeMap::new(),
            default_edge_statements: BTreeMap::new(),
            default_node_statements: BTreeMap::new(),
            nodes: Vec::new(),
            edges: Vec::new(),
        },
        nodes: nodes.iter().map(|node| node.drawing.clone()).collect(),
        edges: edges.iter().map(|edge| edge.drawing.clone()).collect(),
        preamble: String::new(),
        title: None,
        pages,
        layout: Map::new(),
        layout_passes: Vec::new(),
        layout_edges: None,
        label_feedback: false,
        overlays: SceneOverlays {
            cuts: cuts
                .iter()
                .map(|cut| CutOverlay {
                    flag: cut.oriented,
                    toward: cut.final_state.clone(),
                    show_puncture: rooted,
                    ..CutOverlay::new(cut.edges.clone())
                })
                .collect(),
            seam_cuts: glued.then(|| SeamOverlay {
                pairs: seams.to_vec(),
                ..SeamOverlay::default()
            }),
            annulus: glued.then(|| annulus_overlay(seams)),
            ..SceneOverlays::default()
        },
    }
}

/// Typeset every label at its estimated size, centered in that box so small
/// estimation errors stay symmetric.
fn typeset(scene: &Scene, nodes: &[NodeStyle]) -> Result<Typeset> {
    let metrics = scene
        .pages
        .iter()
        .map(LabelSource::estimated_metrics)
        .collect::<std::result::Result<Vec<_>, _>>()?;
    let mut typeset = scene.typeset_mathml(&metrics)?;
    for page in &mut typeset.pages {
        page.body = page.body.replacen(
            "width:max-content",
            "display:flex;align-items:center;justify-content:center;width:100%;height:100%;white-space:nowrap",
            1,
        );
    }
    for node in nodes {
        if let (Some(page), Some(ink)) = (
            node.drawing.label,
            node.label.as_ref().and_then(|label| label.ink),
        ) {
            let body = &mut typeset.pages[page].body;
            *body = body.replacen("font-size:9px", &format!("color:{ink};font-size:9px"), 1);
        }
    }
    Ok(typeset)
}

#[cfg(test)]
mod tests;
