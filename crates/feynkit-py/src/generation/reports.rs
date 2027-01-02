use super::{Bound, PyAny, PyModule, PyResult, Python, pyclass, pymethods};
use crate::display;
use feynkit_generator::{Counts, GenerationProgress, GenerationReport, LoopCounts, Stage};
pub use linnet_py::PyPlanReport;
use pyo3::types::PyDict;
use pyo3::types::{PyAnyMethods, PyDictMethods, PyModuleMethods};
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::gen_stub_pyclass_enum;
#[cfg(feature = "python-stubs")]
use pyo3_stub_gen::derive::{gen_stub_pyclass, gen_stub_pymethods};
#[cfg(not(feature = "python-stubs"))]
use pyo3_stub_gen_derive::remove_gen_stub;
use std::fmt::{Display, Write};
use std::ops::{Add, Div, Mul, Rem};

/// A stage in the diagram generation, construction, selection, or grouping pipeline.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> events = []
/// >>> run = hep.diagram.Run(progress=lambda event: events.append(event) or True)
/// >>> counts = request.count(run=run)
/// >>> assert counts.complete and events
/// >>> assert any(event.stage == hep.diagram.Stage.Skeletons for event in events)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass_enum)]
#[pyclass(
    name = "Stage",
    from_py_object,
    module = "symbolica.community.hepkit.diagram",
    frozen,
    eq,
    eq_int,
    hash
)]
#[derive(Clone, Copy, PartialEq, Eq, Hash)]
pub enum PyStage {
    Skeletons,
    Dressing,
    Prepare,
    Routing,
    Numerators,
    Selection,
    ZeroColor,
    GroupingPreparation,
    GroupingSamples,
    GroupingComparison,
    Grouping,
    Done,
}
impl From<Stage> for PyStage {
    fn from(stage: Stage) -> Self {
        match stage {
            Stage::Skeletons => Self::Skeletons,
            Stage::Dressing => Self::Dressing,
            Stage::Prepare => Self::Prepare,
            Stage::Routing => Self::Routing,
            Stage::Numerators => Self::Numerators,
            Stage::Selection => Self::Selection,
            Stage::ZeroColor => Self::ZeroColor,
            Stage::GroupingPreparation => Self::GroupingPreparation,
            Stage::GroupingSamples => Self::GroupingSamples,
            Stage::GroupingComparison => Self::GroupingComparison,
            Stage::Grouping => Self::Grouping,
            Stage::Done => Self::Done,
        }
    }
}

/// Exact generation totals returned by count() on a request, before numerator construction. Integers have arbitrary precision; sum_inv_aut and physical_weight are exact fractions. Interrupted prefixes have complete=False.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> counts = request.count()
/// >>> assert counts.complete and counts.diagrams > 0
/// >>> assert counts.sum_inv_aut > 0
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(name = "Counts", module = "symbolica.community.hepkit.diagram", frozen)]
pub struct PyCounts(pub(super) Counts);
impl PyCounts {
    // Power-of-two radix bypasses Python's decimal digit limit for exact large counts.
    pub(super) fn integer(
        py: Python<'_>,
        value: impl std::fmt::LowerHex,
    ) -> PyResult<Bound<'_, PyAny>> {
        py.import("builtins")?
            .getattr("int")?
            .call1((format!("{value:x}"), 16))
    }
    fn fraction(
        py: Python<'_>,
        numerator: impl std::fmt::LowerHex,
        denominator: impl std::fmt::LowerHex,
    ) -> PyResult<Bound<'_, PyAny>> {
        py.import("fractions")?.getattr("Fraction")?.call1((
            Self::integer(py, numerator)?,
            Self::integer(py, denominator)?,
        ))
    }
}
/// Exact generation totals for a single loop order, obtained from Counts.per_loop.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> counts = request.count()
/// >>> loop_counts = counts.per_loop[0]
/// >>> assert loop_counts.diagrams == counts.diagrams
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "LoopCounts",
    module = "symbolica.community.hepkit.diagram",
    frozen
)]
pub struct PyLoopCounts(LoopCounts, bool);

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyCounts {
    /// Number of complete untyped skeletons accepted by enumeration.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert counts.skeletons > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn skeletons<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.skeletons)
    }
    /// Number of complete field and interaction assignments visited before physical preparation filters.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert counts.dressings > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn dressings<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.dressings)
    }
    /// Number of physically prepared assignments retained before numerator construction.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert counts.diagrams > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn diagrams<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.diagrams)
    }
    /// Exact sum of inverse automorphism orders of retained prepared diagrams.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert counts.sum_inv_aut > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="fractions.Fraction",imports=("fractions")))]
    fn sum_inv_aut<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::fraction(py, self.0.sum_inv_aut.numer(), self.0.sum_inv_aut.denom())
    }
    /// Exact physical weight including signed process factors; distinct from the unsigned inverse-automorphism sum.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> weight = counts.physical_weight
    /// >>> assert weight.denominator > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="fractions.Fraction",imports=("fractions")))]
    fn physical_weight<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::fraction(
            py,
            self.0.physical_weight.numer(),
            self.0.physical_weight.denom(),
        )
    }
    /// Whether enumeration finished without cancellation.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert counts.complete
    #[getter]
    fn complete(&self) -> bool {
        self.0.complete
    }
    /// Loop order to exact totals mapping for the observed search.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert sum(c.diagrams for c in counts.per_loop.values()) == counts.diagrams
    #[getter]
    #[gen_stub(override_return_type(type_repr = "dict[int, LoopCounts]"))]
    fn per_loop<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let result = PyDict::new(py);
        for (&loops, counts) in &self.0.per_loop {
            // A loop order of an interrupted search is an observed prefix too.
            result.set_item(loops, PyLoopCounts(counts.clone(), self.0.complete))?;
        }
        Ok(result)
    }
    /// The names of the counterterm rules that the request leaves out.
    ///
    /// It leaves them out by not naming the coupling order that counts their loops. The list
    /// is empty if there are none.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert counts.omitted_counterterms == []
    #[getter]
    fn omitted_counterterms(&self) -> Vec<String> {
        (self.0.omitted_counterterms.as_ref())
            .map_or_else(Vec::new, |omitted| omitted.rules.clone())
    }
    /// Return a compact summary of these generation totals.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "Counts(" in repr(counts)
    fn __repr__(&self) -> String {
        let omitted = (self.0.omitted_counterterms.as_ref())
            .map(|omitted| format!(", omitted_counterterms={:?}", omitted.rules));
        format!(
            "Counts(diagrams={}, skeletons={}, dressings={}, sum_inv_aut={}, complete={}{})",
            self.0.diagrams,
            self.0.skeletons,
            self.0.dressings,
            self.0.sum_inv_aut,
            self.0.complete,
            omitted.unwrap_or_default()
        )
    }
    /// Render these exact generation counts and per-loop totals as an HTML summary card.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> html = counts._repr_html_()
    /// >>> assert "Diagram counts" in html
    fn _repr_html_(&self) -> String {
        counts_html(&self.0)
    }
}

#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyLoopCounts {
    /// Number of complete untyped skeletons accepted by enumeration.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert loop_counts.skeletons > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn skeletons<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.skeletons)
    }
    /// Number of complete field and interaction assignments visited before physical preparation filters.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert loop_counts.dressings > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn dressings<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.dressings)
    }
    /// Number of physically prepared assignments retained before numerator construction.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert loop_counts.diagrams > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn diagrams<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.0.diagrams)
    }
    /// Exact sum of inverse automorphism orders of retained prepared diagrams.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert loop_counts.sum_inv_aut > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="fractions.Fraction",imports=("fractions")))]
    fn sum_inv_aut<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::fraction(py, self.0.sum_inv_aut.numer(), self.0.sum_inv_aut.denom())
    }
    /// Exact physical weight including signed process factors; distinct from the unsigned inverse-automorphism sum.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> weight = loop_counts.physical_weight
    /// >>> assert weight.denominator > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="fractions.Fraction",imports=("fractions")))]
    fn physical_weight<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::fraction(
            py,
            self.0.physical_weight.numer(),
            self.0.physical_weight.denom(),
        )
    }
    /// Return a compact summary of these single-loop totals.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "LoopCounts(" in repr(loop_counts)
    fn __repr__(&self) -> String {
        format!(
            "LoopCounts(diagrams={}, skeletons={}, dressings={}, sum_inv_aut={})",
            self.0.diagrams, self.0.skeletons, self.0.dressings, self.0.sum_inv_aut
        )
    }
    /// Render these single-loop counts as an HTML summary card.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "Loop counts" in loop_counts._repr_html_()
    fn _repr_html_(&self) -> String {
        loop_counts_html(&self.0, self.1)
    }
}

// Count dashboards: sit flush in the notebook cell without a separate outer card
// border, sharing Spenso's soft borderless tiles and blue accent tokens.
const COUNTS_CSS: &str = concat!(
    ".feynkit-counts{container-type:inline-size;max-width:100%;padding:.35rem 0;color:inherit;",
    "font-variant-numeric:tabular-nums;--fk-accent:#245b91;",
    "--fk-selected:color-mix(in srgb,#245b91 12%,transparent);",
    "--fk-soft:color-mix(in srgb,currentColor 4.5%,transparent);",
    "--fk-line:color-mix(in srgb,currentColor 14%,transparent)}",
    "@media(prefers-color-scheme:dark){.feynkit-counts{--fk-accent:#a4cdf7;",
    "--fk-selected:color-mix(in srgb,#a4cdf7 16%,transparent)}}",
    ":is(.dark,[data-theme=\"dark\"],[data-jp-theme-light=\"false\"]) .feynkit-counts{",
    "--fk-accent:#a4cdf7;--fk-selected:color-mix(in srgb,#a4cdf7 16%,transparent)}",
    ":is(.light,[data-theme=\"light\"],[data-jp-theme-light=\"true\"]) .feynkit-counts{",
    "--fk-accent:#245b91;--fk-selected:color-mix(in srgb,#245b91 12%,transparent)}",
    ".feynkit-counts .fk-counts-card{display:grid;gap:.65rem;min-width:0;padding:0;box-sizing:border-box;",
    "border:0;background:transparent}",
    ".feynkit-counts .fk-counts-head{display:flex;flex-wrap:wrap;align-items:center;gap:.25rem .7rem}",
    ".feynkit-counts .fk-counts-title{font-weight:600}",
    ".feynkit-counts .fk-counts-badge{display:inline-flex;align-items:center;gap:.4em;padding:.1rem .55rem;",
    "border-radius:6px;font-size:.78em;border:1px solid transparent;background:var(--fk-soft)}",
    ".feynkit-counts .fk-counts-badge::before{content:\"\";width:.45em;height:.45em;border-radius:50%;",
    "background:currentColor}",
    ".feynkit-counts[data-status=\"incomplete\"] .fk-counts-badge{border-style:dashed;border-color:var(--fk-line)}",
    ".feynkit-counts[data-status=\"incomplete\"] .fk-counts-badge::before{background:transparent;",
    "box-shadow:inset 0 0 0 1px currentColor}",
    ".feynkit-counts .fk-counts-kpis{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,7.5rem),1fr));",
    "gap:.45rem}",
    ".feynkit-counts .fk-counts-kpi{display:flex;flex-direction:column;gap:.1rem;min-width:0;padding:.4rem .6rem;",
    "border-radius:6px;background:var(--fk-soft)}",
    ".feynkit-counts .fk-counts-kpi[data-primary]{background:var(--fk-selected);",
    "box-shadow:inset 0 0 0 1px color-mix(in srgb,var(--fk-accent) 45%,transparent)}",
    ".feynkit-counts .fk-counts-label{font-size:.72em;letter-spacing:.04em;text-transform:uppercase;opacity:.65}",
    ".feynkit-counts .fk-counts-value{font-size:1.02em;font-weight:600;overflow-wrap:anywhere}",
    ".feynkit-counts .fk-counts-kpi[data-primary] .fk-counts-value{font-size:1.32em;color:var(--fk-accent)}",
    ".feynkit-counts .fk-counts-funnel{display:grid;grid-template-columns:max-content minmax(3rem,1fr) minmax(0,auto);",
    "gap:.25rem .6rem;align-items:center;font-size:.88em}",
    ".feynkit-counts .fk-counts-track{display:block;height:.45rem;min-width:3rem;border-radius:999px;overflow:hidden;",
    "background:var(--fk-soft)}",
    ".feynkit-counts .fk-counts-fill{display:block;height:100%;border-radius:inherit;",
    "background:var(--fk-accent);opacity:.8}",
    ".feynkit-counts .fk-counts-fill[data-nonzero]{min-width:2px}",
    ".feynkit-counts .fk-counts-num{text-align:right;overflow-wrap:anywhere}",
    ".feynkit-counts .fk-counts-note{grid-column:1/-1;opacity:.65}",
    ".feynkit-counts .fk-counts-loops-wrap{max-width:100%;overflow-x:auto}",
    ".feynkit-counts table.fk-counts-loops{border-collapse:collapse;width:100%;margin:0;font-size:.88em;",
    "border:0;background:transparent}",
    ".feynkit-counts .fk-counts-loops tr:nth-child(n){border:0;background:transparent}",
    ".feynkit-counts .fk-counts-loops th,.feynkit-counts .fk-counts-loops td{padding:.25rem .5rem;border:0;",
    "background:transparent;text-align:right;vertical-align:middle;white-space:nowrap}",
    ".feynkit-counts .fk-counts-loops th:first-child,.feynkit-counts .fk-counts-loops td:first-child{padding-left:0}",
    ".feynkit-counts .fk-counts-loops th:last-child,.feynkit-counts .fk-counts-loops td:last-child{padding-right:0}",
    ".feynkit-counts .fk-counts-loops thead th{font-weight:500;opacity:.65;",
    "border-bottom:1px solid var(--fk-line)}",
    ".feynkit-counts .fk-counts-loops tbody th{text-align:left;font-weight:600}",
    ".feynkit-counts .fk-counts-loops .fk-counts-bar-cell{width:45%;min-width:9rem}",
    ".feynkit-counts .fk-counts-inline{display:flex;align-items:center;gap:.5rem}",
    ".feynkit-counts .fk-counts-inline .fk-counts-track{flex:1 1 auto}",
    ".feynkit-counts code{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;",
    "font-size:.9em;background:none;color:inherit;padding:0;overflow-wrap:anywhere}",
);

/// Exact arbitrary-precision unsigned integer arithmetic, as `BigUint` provides it.
///
/// The display helpers stay generic over the standard operator traits instead of
/// naming the count type, so every width and ratio is computed exactly, without any
/// floating-point overflow, `NaN` or infinity.
trait ExactCount:
    Clone
    + Ord
    + Display
    + From<u32>
    + Add<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Rem<Output = Self>
{
}

impl<T> ExactCount for T where
    T: Clone
        + Ord
        + Display
        + From<u32>
        + Add<Output = T>
        + Mul<Output = T>
        + Div<Output = T>
        + Rem<Output = T>
{
}

/// Exact figures of one count summary.
struct CountFigures<'a, N> {
    skeletons: &'a N,
    dressings: &'a N,
    diagrams: &'a N,
    sum_inv_aut: String,
    physical_weight: String,
}

/// Figures of the totals of a search.
fn total_figures(counts: &Counts) -> CountFigures<'_, impl ExactCount> {
    CountFigures {
        skeletons: &counts.skeletons,
        dressings: &counts.dressings,
        diagrams: &counts.diagrams,
        sum_inv_aut: counts.sum_inv_aut.to_string(),
        physical_weight: counts.physical_weight.to_string(),
    }
}

/// Figures of one loop order.
fn loop_figures(counts: &LoopCounts) -> CountFigures<'_, impl ExactCount> {
    CountFigures {
        skeletons: &counts.skeletons,
        dressings: &counts.dressings,
        diagrams: &counts.diagrams,
        sum_inv_aut: counts.sum_inv_aut.to_string(),
        physical_weight: counts.physical_weight.to_string(),
    }
}

/// The largest of `values`, or zero without values.
fn max_count<'a, N: ExactCount + 'a>(values: impl IntoIterator<Item = &'a N>) -> N {
    values
        .into_iter()
        .max()
        .cloned()
        .unwrap_or_else(|| N::from(0))
}

/// `value / max` in basis points, rounded half up and clamped to `0..=10000`; zero
/// when `max` is zero. Pure integer arithmetic, so it is exact at any magnitude.
fn basis_points<N: ExactCount>(value: &N, max: &N) -> u32 {
    let zero = N::from(0);
    if *max == zero {
        return 0;
    }
    let scaled = (value.clone() * N::from(10_000) + max.clone() / N::from(2)) / max.clone();
    let points = scaled.min(N::from(10_000));
    points
        .to_string()
        .parse()
        .expect("basis points are clamped to 0..=10000")
}

/// A CSS bar fill for `value` relative to `max`; empty when `max` is zero.
fn bar_fill<N: ExactCount>(html: &mut String, value: &N, max: &N) {
    let points = basis_points(value, max);
    let nonzero = if *value != N::from(0) {
        " data-nonzero"
    } else {
        ""
    };
    write!(
        html,
        "<span class=\"fk-counts-track\" aria-hidden=\"true\">\
         <span class=\"fk-counts-fill\"{nonzero} style=\"width:{}.{:02}%\"></span></span>",
        points / 100,
        points % 100
    )
    .expect("writing to String cannot fail");
}

/// `numerator · factor / denominator` rounded half up to one decimal place in exact
/// integer arithmetic, or `None` for a zero denominator.
fn exact_tenths<N: ExactCount>(numerator: &N, denominator: &N, factor: u32) -> Option<String> {
    if *denominator == N::from(0) {
        return None;
    }
    let tenths = (numerator.clone() * N::from(factor) * N::from(10)
        + denominator.clone() / N::from(2))
        / denominator.clone();
    Some(format!(
        "{}.{}",
        tenths.clone() / N::from(10),
        tenths % N::from(10)
    ))
}

/// Header, KPI grid, and stage funnel shared by `Counts` and `LoopCounts` cards.
/// The caller appends any further sections and closes with `</div></section>`.
fn counts_card_open<N: ExactCount>(
    title: &str,
    status: &str,
    badge: &str,
    figures: &CountFigures<'_, N>,
) -> String {
    let mut html = format!(
        "<style>{COUNTS_CSS}</style><section class=\"feynkit-counts\" data-status=\"{status}\">\
         <div class=\"fk-counts-card\"><div class=\"fk-counts-head\">\
         <span class=\"fk-counts-title\">{title}</span>\
         <span class=\"fk-counts-badge\">{badge}</span></div><div class=\"fk-counts-kpis\">"
    );
    let kpis = [
        (
            "Diagrams",
            " data-primary",
            figures.diagrams.to_string(),
            false,
        ),
        ("Skeletons", "", figures.skeletons.to_string(), false),
        ("Dressings", "", figures.dressings.to_string(), false),
        ("Sum 1/Aut", "", figures.sum_inv_aut.clone(), true),
        ("Physical weight", "", figures.physical_weight.clone(), true),
    ];
    for (label, primary, value, fraction) in kpis {
        let value = display::escape_html(&value);
        let value = if fraction {
            format!("<code>{value}</code>")
        } else {
            value
        };
        write!(
            html,
            "<div class=\"fk-counts-kpi\"{primary}><span class=\"fk-counts-label\">{label}</span>\
             <span class=\"fk-counts-value\">{value}</span></div>"
        )
        .expect("writing to String cannot fail");
    }
    html.push_str("</div><div class=\"fk-counts-funnel\" aria-label=\"Stage funnel\">");
    let stages = [
        ("Skeletons", figures.skeletons),
        ("Dressings", figures.dressings),
        ("Diagrams", figures.diagrams),
    ];
    let max = max_count(stages.iter().map(|(_, value)| *value));
    for (label, value) in stages {
        write!(html, "<span>{label}</span>").expect("writing to String cannot fail");
        bar_fill(&mut html, value, &max);
        write!(
            html,
            "<span class=\"fk-counts-num\">{}</span>",
            display::escape_html(&value.to_string())
        )
        .expect("writing to String cannot fail");
    }
    // Ratios are rounded to one decimal place, so they are marked approximate.
    let notes = [
        exact_tenths(figures.dressings, figures.skeletons, 1)
            .map(|ratio| format!("\u{2248} \u{d7}{ratio} dressings per skeleton")),
        exact_tenths(figures.diagrams, figures.dressings, 100)
            .map(|percent| format!("\u{2248} {percent}% of dressings retained as diagrams")),
    ]
    .into_iter()
    .flatten()
    .collect::<Vec<_>>();
    if !notes.is_empty() {
        write!(
            html,
            "<span class=\"fk-counts-note\">{}</span>",
            notes.join(" \u{b7} ")
        )
        .expect("writing to String cannot fail");
    }
    html.push_str("</div>");
    html
}

/// Per-loop table with a proportional diagram bar per loop order.
fn per_loop_table(html: &mut String, counts: &Counts) {
    let rows = counts
        .per_loop
        .iter()
        .map(|(loops, counts)| (loops, loop_figures(counts)))
        .collect::<Vec<_>>();
    let max = max_count(rows.iter().map(|(_, figures)| figures.diagrams));
    html.push_str(
        "<div class=\"fk-counts-loops-wrap\"><table class=\"fk-counts-loops\"><thead><tr>\
         <th scope=\"col\">Loops</th><th scope=\"col\">Diagrams</th><th scope=\"col\">Skeletons</th>\
         <th scope=\"col\">Dressings</th><th scope=\"col\">Sum 1/Aut</th></tr></thead><tbody>",
    );
    for (loops, figures) in rows {
        write!(
            html,
            "<tr><th scope=\"row\">{loops}</th><td class=\"fk-counts-bar-cell\">\
             <span class=\"fk-counts-inline\">"
        )
        .expect("writing to String cannot fail");
        bar_fill(html, figures.diagrams, &max);
        write!(
            html,
            "<span class=\"fk-counts-num\">{}</span></span></td><td>{}</td><td>{}</td>\
             <td><code>{}</code></td></tr>",
            display::escape_html(&figures.diagrams.to_string()),
            display::escape_html(&figures.skeletons.to_string()),
            display::escape_html(&figures.dressings.to_string()),
            display::escape_html(&figures.sum_inv_aut),
        )
        .expect("writing to String cannot fail");
    }
    html.push_str("</tbody></table></div>");
}

/// Deterministic, script-free dashboard for `Counts._repr_html_()`.
fn counts_html(counts: &Counts) -> String {
    let (status, badge) = if counts.complete {
        ("completed", "Exact count \u{b7} completed")
    } else {
        ("incomplete", "Incomplete prefix \u{b7} incomplete")
    };
    let mut html = counts_card_open("Diagram counts", status, badge, &total_figures(counts));
    if !counts.per_loop.is_empty() {
        per_loop_table(&mut html, counts);
    }
    if let Some(omitted) = &counts.omitted_counterterms {
        let omitted = display::escape_html(&omitted.to_string());
        write!(html, "<p class=\"fk-counts-note\">{omitted}</p>")
            .expect("writing to String cannot fail");
    }
    html.push_str("</div></section>");
    html
}

/// Deterministic, script-free card for `LoopCounts._repr_html_()`.
///
/// `complete` is the completion of the search the loop order came from: a loop order
/// of an interrupted search is only an observed prefix.
fn loop_counts_html(counts: &LoopCounts, complete: bool) -> String {
    let (status, badge) = if complete {
        ("exact", "Exact count")
    } else {
        ("incomplete", "Observed prefix \u{b7} incomplete")
    };
    let mut html = counts_card_open("Loop counts", status, badge, &loop_figures(counts));
    html.push_str("</div></section>");
    html
}

/// An owned progress snapshot delivered to Run.progress. It remains readable after the callback returns.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> events = []
/// >>> run = hep.diagram.Run(progress=lambda event: events.append(event) or True)
/// >>> counts = request.count(run=run)
/// >>> assert counts.complete and events
/// >>> assert all(event.completed >= 0 for event in events)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "GenerationProgress",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyGenerationProgress {
    pub(super) inner: GenerationProgress,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyGenerationProgress {
    /// Exact number of completed items in this progress stage.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert all(event.completed >= 0 for event in events)
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn completed<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.inner.completed)
    }
    /// Exact number of zero numerators reported removed so far.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert all(event.zero_numerator_count == 0 for event in events)
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn zero_numerator_count<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.inner.zero_numerator_count)
    }
    /// Stage that produced this snapshot.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert any(event.stage == hep.diagram.Stage.Skeletons for event in events)
    #[getter]
    fn stage(&self) -> PyStage {
        self.inner.stage.into()
    }
    /// Expected stage total when known, otherwise None.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> known_totals = [event.total for event in events if event.total is not None]
    /// >>> assert all(total >= 0 for total in known_totals)
    #[getter]
    #[gen_stub(override_return_type(type_repr = "int | None"))]
    fn total<'py>(&self, py: Python<'py>) -> PyResult<Option<Bound<'py, PyAny>>> {
        self.inner
            .total
            .as_ref()
            .map(|v| PyCounts::integer(py, v))
            .transpose()
    }
}

/// An owned report from a generated or built diagram set. A cancelled run returns completed=False.
///
/// Examples
/// --------
/// >>> from symbolica.community import hepkit as hep
/// >>> model = hep.Model.standard_model()
/// >>> request = model.process([11, -11], [22, 22]).amplitude_request(loops=0)
/// >>> generated = request.generate()
/// >>> report = generated.report
/// >>> assert report.completed and report.retained_count == len(generated)
#[cfg_attr(feature = "python-stubs", gen_stub_pyclass)]
#[pyclass(
    name = "GenerationReport",
    module = "symbolica.community.hepkit.diagram",
    frozen,
    from_py_object
)]
#[derive(Clone)]
pub struct PyGenerationReport {
    pub(super) inner: GenerationReport,
}
#[cfg_attr(feature = "python-stubs", gen_stub_pymethods)]
#[cfg_attr(not(feature = "python-stubs"), remove_gen_stub)]
#[pymethods]
impl PyGenerationReport {
    /// Complete untyped topologies accepted during enumeration; infeasible loop partitions contribute none.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert report.topology_count > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn topology_count<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.inner.topology_count)
    }
    /// Complete assignments before cut and charge-conjugation filters.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert report.interaction_assignment_count > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn interaction_assignment_count<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.inner.interaction_assignment_count)
    }
    /// Diagrams retained at the stage that produced this report.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert report.retained_count > 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn retained_count<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.inner.retained_count)
    }
    /// Exact number of zero numerators removed by the reported operation.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert report.zero_numerator_count == 0
    #[getter]
    #[gen_stub(override_return_type(type_repr="builtins.int",imports=("builtins")))]
    fn zero_numerator_count<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyAny>> {
        PyCounts::integer(py, &self.inner.zero_numerator_count)
    }
    /// The names of the counterterm rules that the request leaves out.
    ///
    /// It leaves them out by not naming the coupling order that counts their loops. The list
    /// is empty if there are none.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert report.omitted_counterterms == []
    #[getter]
    fn omitted_counterterms(&self) -> Vec<String> {
        (self.inner.omitted_counterterms.as_ref())
            .map_or_else(Vec::new, |omitted| omitted.rules.clone())
    }
    /// Whether the reported operation completed without cancellation.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert report.completed
    #[getter]
    fn completed(&self) -> bool {
        self.inner.completed
    }
    /// Return the report counters as a compact diagnostic.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "retained_count" in repr(report)
    fn __repr__(&self) -> String {
        format!("{:?}", self.inner)
    }
    /// Render the report counters as a notebook card.
    ///
    /// Examples
    /// --------
    /// Using the setup in this class example:
    ///
    /// >>> assert "<table" in report._repr_html_()
    pub(super) fn _repr_html_(&self) -> String {
        let mut rows = vec![
            (
                "Topologies",
                display::escape_html(&self.inner.topology_count.to_string()),
            ),
            (
                "Interaction assignments",
                display::escape_html(&self.inner.interaction_assignment_count.to_string()),
            ),
            (
                "retained diagrams",
                display::escape_html(&self.inner.retained_count.to_string()),
            ),
            (
                "Zero numerators removed",
                display::escape_html(&self.inner.zero_numerator_count.to_string()),
            ),
        ];
        if let Some(omitted) = &self.inner.omitted_counterterms {
            let omitted = display::escape_html(&omitted.to_string());
            rows.push(("Counterterm rules left out", omitted));
        }
        display::record_html(
            if self.inner.completed {
                "completed"
            } else {
                "cancelled"
            },
            "Generation report",
            &rows,
        )
    }
}

pub(super) fn register(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.add_class::<PyStage>()?;
    module.add_class::<PyCounts>()?;
    module.add_class::<PyLoopCounts>()?;
    module.add_class::<PyGenerationProgress>()?;
    module.add_class::<PyGenerationReport>()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn balanced(html: &str) {
        for tag in ["section", "div", "span", "table", "tr", "code"] {
            assert_eq!(
                html.matches(&format!("<{tag}>")).count()
                    + html.matches(&format!("<{tag} ")).count(),
                html.matches(&format!("</{tag}>")).count(),
                "unbalanced <{tag}> in {html}"
            );
        }
    }

    #[test]
    fn counts_dashboard_keeps_exact_figures_and_handles_zero() {
        let empty = counts_html(&Counts::default());
        balanced(&empty);
        for needle in [
            "Diagram counts",
            "incomplete",
            "Incomplete prefix",
            "width:0.00%",
        ] {
            assert!(empty.contains(needle), "missing {needle} in {empty}");
        }
        assert!(!empty.contains("NaN") && !empty.contains("inf"));
        assert!(
            !empty.contains("class=\"fk-counts-note\"")
                && !empty.contains("class=\"fk-counts-loops\"")
        );

        let huge = "123456789012345678901234567890123456789012345678901234567890";
        let one_loop = LoopCounts {
            diagrams: 3_u32.into(),
            ..LoopCounts::default()
        };
        let counts = Counts {
            skeletons: 4_u32.into(),
            dressings: 10_u32.into(),
            diagrams: huge.parse().unwrap(),
            per_loop: [(1, one_loop), (2, LoopCounts::default())].into(),
            complete: true,
            ..Counts::default()
        };
        let html = counts_html(&counts);
        balanced(&html);
        for needle in [
            "Exact count \u{b7} completed",
            &format!("<span class=\"fk-counts-value\">{huge}</span>"),
            "\u{2248} \u{d7}2.5 dressings per skeleton",
            "<th scope=\"row\">1</th>",
            "<th scope=\"row\">2</th>",
            "style=\"width:100.00%\"",
        ] {
            assert!(html.contains(needle), "missing {needle} in {html}");
        }
        // Even a retention ratio far beyond any machine integer is exact.
        let retained = format!("\u{2248} {huge}0.0% of dressings retained as diagrams");
        assert!(html.contains(&retained), "missing {retained} in {html}");
        assert!(
            html.contains("border:0;background:transparent")
                && html.contains("prefers-color-scheme:dark")
                && !html.contains("<script")
        );

        let loop_html = loop_counts_html(&LoopCounts::default(), true);
        balanced(&loop_html);
        assert!(loop_html.contains("Loop counts") && loop_html.contains("Exact count"));
        assert!(loop_html.contains("data-status=\"exact\""));
    }

    /// An exact count parsed from its decimal digits.
    fn count(decimal: &str) -> LoopCounts {
        LoopCounts {
            diagrams: decimal.parse().unwrap(),
            ..LoopCounts::default()
        }
    }

    /// Every bar width in `html`, which must be a valid CSS percentage in `0..=100`.
    fn bar_widths(html: &str) -> Vec<String> {
        let widths: Vec<String> = html
            .split("style=\"width:")
            .skip(1)
            .map(|rest| rest[..rest.find('"').unwrap()].to_owned())
            .collect();
        for width in &widths {
            let digits = width.strip_suffix('%').expect("a percentage");
            let (whole, fraction) = digits.split_once('.').expect("two decimals");
            assert_eq!(fraction.len(), 2, "{width}");
            let whole: u32 = whole.parse().unwrap_or_else(|_| panic!("{width}"));
            let fraction: u32 = fraction.parse().unwrap_or_else(|_| panic!("{width}"));
            assert!(whole * 100 + fraction <= 10_000, "{width}");
        }
        widths
    }

    #[test]
    fn huge_counts_keep_exact_digits_and_valid_bar_widths() {
        let e400 = format!("1{}", "0".repeat(400));
        let e399 = format!("1{}", "0".repeat(399));
        let counts = Counts {
            skeletons: e399.parse().unwrap(),
            dressings: e400.parse().unwrap(),
            diagrams: e399.parse().unwrap(),
            per_loop: [(0, count(&e400)), (1, count(&e399)), (2, count("0"))].into(),
            complete: true,
            ..Counts::default()
        };
        let html = counts_html(&counts);
        balanced(&html);
        for forbidden in ["NaN", "inf", "e+", "E+"] {
            assert!(!html.contains(forbidden), "{forbidden} in {html}");
        }
        for digits in [&e400, &e399] {
            assert!(html.contains(&format!(">{digits}<")), "lost exact digits");
        }
        // Funnel: 10^399, 10^400, 10^399; per loop: 10^400, 10^399, 0.
        assert_eq!(
            bar_widths(&html),
            ["10.00%", "100.00%", "10.00%", "100.00%", "10.00%", "0.00%"]
        );
        assert_eq!(html.matches(" data-nonzero").count(), 5);
        for note in [
            "\u{2248} \u{d7}10.0 dressings per skeleton",
            "\u{2248} 10.0% of dressings retained as diagrams",
        ] {
            assert!(html.contains(note), "missing {note} in {html}");
        }

        let loop_html = loop_counts_html(&count(&e400), true);
        assert_eq!(bar_widths(&loop_html), ["0.00%", "0.00%", "100.00%"]);
        assert!(loop_html.contains(&format!(">{e400}<")));
        assert!(!loop_html.contains("NaN") && !loop_html.contains("inf"));
    }

    #[test]
    fn loop_counts_of_an_interrupted_search_are_an_observed_prefix() {
        let incomplete = Counts {
            per_loop: [(1, count("7"))].into(),
            complete: false,
            ..Counts::default()
        };
        let loop_counts = &incomplete.per_loop[&1];
        let html = loop_counts_html(loop_counts, incomplete.complete);
        balanced(&html);
        assert!(html.contains("data-status=\"incomplete\""));
        assert!(html.contains("Observed prefix \u{b7} incomplete"));
        assert!(!html.contains("Exact count"));
        let complete = loop_counts_html(loop_counts, true);
        assert!(complete.contains("Exact count") && !complete.contains("Observed prefix"));
    }

    #[test]
    fn exact_ratios_round_in_integer_arithmetic() {
        let n = |decimal: &str| count(decimal).diagrams;
        assert_eq!(exact_tenths(&n("10"), &n("4"), 1).as_deref(), Some("2.5"));
        assert_eq!(exact_tenths(&n("1"), &n("3"), 100).as_deref(), Some("33.3"));
        assert_eq!(exact_tenths(&n("2"), &n("3"), 100).as_deref(), Some("66.7"));
        assert_eq!(exact_tenths(&n("5"), &n("0"), 1), None);
        let nines = "9".repeat(40);
        assert_eq!(
            exact_tenths(&n(&nines), &n("1"), 1),
            Some(format!("{nines}.0"))
        );
        assert_eq!(basis_points(&n("1"), &n("3")), 3_333);
        assert_eq!(basis_points(&n("2"), &n("3")), 6_667);
        assert_eq!(basis_points(&n("5"), &n("0")), 0);
        assert_eq!(basis_points(&n("7"), &n("3")), 10_000);
    }
}
