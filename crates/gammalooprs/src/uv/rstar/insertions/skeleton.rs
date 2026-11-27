//! Skeleton mode: native dressed skeletons whose two-valent hole vertices
//! carry complete renormalized two-point functions.
//!
//! A two-point function is stored as the closed form factors of its attached
//! necklace coefficients `e_j` (the representation of
//! `renormalized_insertion_uncached`): with `p` the momentum entering at the
//! near boundary (along the fermion flow for a quark) and `d = 4 - 2 eps`,
//!
//! * gluon: `e_j = a_j p^2 g^{mu nu} + b_j p^mu p^nu`,
//! * ghost: `e_j = A_j p^2`,
//! * quark: `e_j = A_j slash(p)`, row index on the outgoing quark line.
//!
//! The form factors are momentum free and slot free, so rows of different
//! graphs add without any isomorphism transport. A hole tensor is rebuilt from
//! them in the hole's own frame. Evaluation uses the necklace basis: each hole
//! of order `N` becomes, for `j = 0..N`, a chain of `j` scalar bubbles with
//! the coefficient `e_j` on its first vertex (the per-graph identity
//! `Delta(G) = sum_j Delta(H_j[e_j])`, linear in `e_j`).
use super::*;
use feynkit_graph::{DiagramEndpoint, DiagramHalfEdge};
use spenso::{
    network::{library::symbolic::ETS, tags::SPENSO_TAG},
    structure::representation::{Minkowski, RepName},
};

/// The quantum field of a hole or of a two-point function.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum HoleField {
    Gluon,
    Ghost,
    Quark,
}

impl HoleField {
    pub fn of_particle(particle: &feynkit_model::Particle) -> Result<Self> {
        if particle.is_ghost() {
            Ok(Self::Ghost)
        } else if particle.is_fermion() {
            Ok(Self::Quark)
        } else if particle.is_vector() {
            Ok(Self::Gluon)
        } else {
            Err(eyre!(
                "skeleton holes support gluon, ghost and quark lines, not {}",
                particle.name
            ))
        }
    }

    /// Number of closed form factors per necklace degree.
    pub fn form_factors(self) -> usize {
        match self {
            Self::Gluon => 2,
            Self::Ghost | Self::Quark => 1,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Gluon => "Q",
            Self::Ghost => "c",
            Self::Quark => "q",
        }
    }
}

/// Closed form factors of an attached-necklace coefficient vector:
/// `coefficients[j]` holds `[a_j, b_j]` (gluon) or `[A_j]` (ghost, quark).
/// Entries are Laurent-free polynomials in epsilon (any eps-free scalar
/// symbols, e.g. colour invariants and nf, may multiply them).
#[derive(Clone, Debug, PartialEq)]
pub struct TwoPointRow {
    pub field: HoleField,
    pub coefficients: Vec<Vec<Atom>>,
}

impl TwoPointRow {
    pub fn zero(field: HoleField, loops: usize) -> Self {
        Self {
            field,
            coefficients: vec![vec![Atom::Zero; field.form_factors()]; loops + 1],
        }
    }

    /// The order N of the two-point function (`coefficients.len() - 1`).
    pub fn loops(&self) -> usize {
        self.coefficients.len().saturating_sub(1)
    }

    pub fn is_zero(&self) -> bool {
        self.coefficients
            .iter()
            .all(|row| row.iter().all(|value| value.is_zero()))
    }

    /// `self += weight * other` (`other` may have fewer necklace degrees).
    pub fn add_scaled(&mut self, other: &Self, weight: &Atom) -> Result<()> {
        ensure!(self.field == other.field, "adding two-point rows of different fields");
        ensure!(
            other.coefficients.len() <= self.coefficients.len(),
            "adding a two-point row of higher order"
        );
        for (mine, theirs) in self.coefficients.iter_mut().zip(&other.coefficients) {
            for (a, b) in mine.iter_mut().zip(theirs) {
                *a = (&*a + weight * b).expand();
            }
        }
        Ok(())
    }

    /// Truncate `e_j` at `eps^(depth - N + j - 1)`: the coefficients a hole of
    /// order `N` needs inside a parent of `depth` loops.
    pub fn truncated(&self, depth: usize) -> Result<Self> {
        let n = self.loops() as i64;
        let coefficients = self
            .coefficients
            .iter()
            .enumerate()
            .map(|(j, row)| {
                row.iter()
                    .map(|value| truncate(value, depth as i64 - n + j as i64 - 1))
                    .collect::<Result<Vec<_>>>()
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            field: self.field,
            coefficients,
        })
    }
}

/// How a skeleton hole is evaluated (lane-onegraph DESIGN §1, §5).
///
/// * `Necklace`: one integer-power graph per tuple of bubble powers `(j_h)`,
///   each through a complete R* (the validation route).
/// * `OneGraph`: the skeleton itself, each hole ONE two-valent vertex whose
///   rule is its complete renormalized row `T_F(q) Σ_j d_j y^j` with
///   `y = B (−q²/μ²)^(−ε) − K(B)`; one R* evaluation per entry. Nothing inside
///   the vertex is a subgraph of the forest. The analytic powers become
///   integrals only at the terminal vakint boundary (ep markers).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum SkeletonVertex {
    Necklace,
    OneGraph,
}

impl SkeletonVertex {
    pub fn parse(value: &str) -> Result<Self> {
        match value {
            "necklace" => Ok(Self::Necklace),
            "onegraph" => Ok(Self::OneGraph),
            other => Err(eyre!(
                "unknown skeleton vertex route {other:?} (expected necklace or onegraph)"
            )),
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Necklace => "necklace",
            Self::OneGraph => "onegraph",
        }
    }
}

/// The renormalized row polynomial of one form factor, from the attached
/// necklace coefficients `e_j` (Horner in `y`): `Σ_j d_j y^j` with
/// `d_j = e_j + e_{j+1} K(B) − K(e_{j+1} K(B))` — the arithmetic of the
/// factored route (`factored_insertion`), applied per closed form factor.
/// The coefficients of the powers of `symbol` in the expanded scalar
/// `expanded`: `(m, c_m)`, m ascending (a scalar polynomial in `symbol`).
fn collect_powers(expanded: &Atom, symbol: Symbol) -> Result<Vec<(u32, Atom)>> {
    let summands = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ if expanded.is_zero() => Vec::new(),
        _ => vec![expanded.clone()],
    };
    let mut out = std::collections::BTreeMap::<u32, Vec<Atom>>::new();
    for summand in summands {
        let factors = match summand.as_view() {
            AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
            _ => vec![summand.clone()],
        };
        let mut power = 0_u32;
        let mut rest = Atom::num(1);
        for factor in factors {
            match factor.as_view() {
                AtomView::Var(v) if v.get_symbol() == symbol => power += 1,
                AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Var(v) if v.get_symbol() == symbol) => {
                    let exponent = i64::try_from(p.get_base_exp().1)
                        .ok()
                        .and_then(|e| u32::try_from(e).ok())
                        .ok_or_else(|| eyre!("a non-integer power of the line weight in {summand}"))?;
                    power += exponent;
                }
                _ => {
                    ensure!(
                        !factor.contains_symbol(symbol),
                        "the line weight inside a non-polynomial factor {factor}"
                    );
                    rest = rest * factor;
                }
            }
        }
        out.entry(power).or_default().push(rest);
    }
    Ok(out.into_iter().map(|(m, terms)| (m, Atom::add_many(terms.iter()))).collect())
}

pub(super) fn row_polynomial(e: &[Atom], y: &Atom, kb: &Atom) -> Result<Atom> {
    let pole = |a: &Atom| -> Result<Atom> {
        Ok(a.series(GS.dim_epsilon, 0, -1)?.to_atom().expand())
    };
    let mut factor = Atom::Zero;
    let mut correction = Atom::Zero;
    for (j, value) in e.iter().enumerate().rev() {
        factor = factor * y + value + &correction;
        if j != 0 {
            let product = value * kb;
            correction = &product - pole(&product)?;
        }
    }
    Ok(factor)
}

/// One hole of a native skeleton: a two-valent vertex and its two-point row.
#[derive(Clone, Copy, Debug)]
pub struct SkeletonHole<'a> {
    pub vertex: VertexId,
    pub row: &'a TwoPointRow,
}

fn truncate(value: &Atom, top: i64) -> Result<Atom> {
    if value.is_zero() {
        return Ok(Atom::Zero);
    }
    Ok(value
        .series(GS.dim_epsilon, 0, top)?
        .to_atom()
        .expand())
}

fn momentum(edge: usize) -> Atom {
    function!(
        GS.emr_mom,
        edge,
        Minkowski {}.new_rep(GS.dim).to_symbolic([])
    )
}

fn square(edge: usize) -> Atom {
    let p = momentum(edge);
    function!(SPENSO_TAG.dot, &p, &p)
}

/// Contract an expression without open indices: gamma traces, metrics and
/// momenta to dot products.
fn contract(expression: &Atom) -> Result<Atom> {
    use idenso::{color::ColorSimplifySettings, dirac::GammaSimplifySettings, tensor::AlgebraSettings};
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    let tensor = SymbolicTensor::infer_indexed(cooking.try_cook(expression.expand().as_view())?)?
        .undo_trace()?
        .undo_chain()?
        .simplify_algebra(&AlgebraSettings {
            gamma: Some(GammaSimplifySettings::default()),
            color: Some(ColorSimplifySettings::default()),
            ..Default::default()
        })?;
    // S3-8 of the skeleton-mode sweep: a closed projection must be complete.
    crate::uv::rstar::expression::require_complete_reduction(
        tensor.reduction_status(),
        "skeleton_contract",
    )?;
    let tensor = tensor.to_dots()?;
    Ok(cooking.uncook(tensor.expression().as_view()).expand())
}

/// The owner index of a half-edge in representation `rep` with dimension `dim`,
/// spelled as FeynKit's propagator numerators spell it.
fn half_edge_slot(diagram: &FeynmanDiagram, half_edge: DiagramHalfEdge, rep: impl RepName, dim: usize) -> Result<Atom> {
    let hedge = diagram
        .half_edge_id(half_edge)
        .ok_or_else(|| eyre!("missing hole half-edge"))?;
    let owner = function!(feynkit_graph::symbols::hedge_index(), hedge.0, 1);
    let slot = rep.new_rep(dim).to_symbolic([owner]);
    let edge = diagram
        .edges()
        .find(|(id, _, _)| *id == half_edge.edge)
        .ok_or_else(|| eyre!("missing hole edge"))?
        .2;
    // Colour factoring leaves the residual rules in their reversible cooked
    // encoding; compare with the uncooked spelling, which R* uses.
    let uncooked = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true)
        .uncook(edge.numerator.expression().as_view());
    ensure!(
        edge.numerator.expression().contains(slot.as_view()) || uncooked.contains(slot.as_view()),
        "hole edge {} does not carry the owner slot {slot} in its numerator {}",
        half_edge.edge.0,
        edge.numerator.expression()
    );
    Ok(slot)
}

/// The two-point tensor of a hole rebuilt from its closed form factors in the
/// hole's own frame (`boundary[0]` is the near half-edge; only its momentum
/// appears, as `replacement_terms` requires).
pub(super) fn hole_tensor(
    diagram: &FeynmanDiagram,
    hole: VertexId,
    field: HoleField,
    form_factors: &[Atom],
) -> Result<Atom> {
    ensure!(form_factors.len() == field.form_factors(), "wrong number of form factors");
    let [near, far] = diagram.hole_boundary(hole)?;
    let edge = |half_edge: DiagramHalfEdge| -> Result<&DiagramEdge> {
        Ok(diagram
            .edges()
            .find(|(id, _, _)| *id == half_edge.edge)
            .ok_or_else(|| eyre!("missing hole edge"))?
            .2)
    };
    let particles = [edge(near)?.particle, edge(far)?.particle];
    ensure!(
        particles[0] == particles[1],
        "a hole joins two propagators of the same particle"
    );
    let particle = diagram.model().particle_by_id(particles[0])?;
    ensure!(
        HoleField::of_particle(particle)? == field,
        "the hole's two-point row has field {:?}, its lines are {}",
        field,
        particle.name
    );
    let q = near.edge.0;
    match field {
        HoleField::Gluon => {
            let mu = half_edge_slot(diagram, near, Minkowski {}, 4)?;
            let nu = half_edge_slot(diagram, far, Minkowski {}, 4)?;
            Ok(&form_factors[0] * square(q) * ETS.metric(&mu, &nu)
                + &form_factors[1] * function!(GS.emr_mom, q, &mu) * function!(GS.emr_mom, q, &nu))
        }
        HoleField::Ghost => Ok(&form_factors[0] * square(q)),
        HoleField::Quark => {
            ensure!(
                !particle.is_antiparticle(),
                "quark hole lines must be oriented along the fermion flow"
            );
            // The line enters the hole at the half-edge that is its edge's
            // target and leaves at the one that is a source.
            let (incoming, outgoing) = match (near.endpoint, far.endpoint) {
                (DiagramEndpoint::Target, DiagramEndpoint::Source) => (near, far),
                (DiagramEndpoint::Source, DiagramEndpoint::Target) => (far, near),
                _ => return Err(eyre!("a quark hole must continue its fermion line")),
            };
            let bispinor = idenso::representations::Bispinor {};
            let row = half_edge_slot(diagram, outgoing, bispinor, 4)?;
            let column = half_edge_slot(diagram, incoming, bispinor, 4)?;
            // Both edge momenta point along the fermion flow, so Q(near) is p.
            Ok(&form_factors[0] * function!(idenso::dirac::AGS.gamma, &row, &column, momentum(q)))
        }
    }
}

impl PropagatorInsertionEvaluator {
    /// The attached-necklace coefficients `e_j` (`j = 0..N`) of a standalone
    /// two-point graph (generated or excised), at parent depth `depth`, as
    /// open tensors in the graph's own boundary frame. Cached and stored like
    /// every `renormalized-sigma` row.
    pub fn two_point_coefficients(
        &self,
        graph: &FeynmanDiagram,
        vakint: &Vakint,
        depth: usize,
    ) -> Result<Vec<Atom>> {
        self.insertion_coefficients(graph, vakint, depth)
    }

    /// [`Self::two_point_coefficients`] projected on closed form factors.
    pub fn two_point_row(
        &self,
        graph: &FeynmanDiagram,
        vakint: &Vakint,
        depth: usize,
    ) -> Result<TwoPointRow> {
        let coefficients = self.insertion_coefficients(graph, vakint, depth)?;
        project_two_point(graph, &coefficients, depth)
    }

    /// The projected counterterm of a native dressed skeleton whose holes
    /// carry the given two-point rows: the sum, over every tuple of necklace
    /// degrees `(j_h)` with nonzero coefficients, of the projected counterterm
    /// of the integer-power graph with a chain of `j_h` scalar bubbles at hole
    /// `h` and `e_{j_h}` on its first vertex. `depth` is the skeleton's order
    /// (skeleton loops plus hole orders): each `e_j` of an order-`N` hole is
    /// truncated at `eps^(depth - N + j - 1)`. The caller supplies the root
    /// projection and applies the skeleton's weight, colour and nf.
    pub fn skeleton_counterterm(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        closing: bool,
        project: impl FnMut(&Graph, &Model, &RStarPlan) -> Result<Atom>,
    ) -> Result<Atom> {
        self.skeleton_counterterm_with(
            SkeletonVertex::Necklace,
            skeleton,
            holes,
            vakint,
            depth,
            closing,
            project,
        )
    }

    /// [`Self::skeleton_counterterm`] on an explicit route. `OneGraph` with
    /// holes evaluates ONE graph (DESIGN §5); without holes both routes are
    /// the same single graph. A failure of the one-graph route is an error
    /// naming the skeleton, never a reroute.
    #[allow(clippy::too_many_arguments)]
    pub fn skeleton_counterterm_with(
        &self,
        route: SkeletonVertex,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        closing: bool,
        mut project: impl FnMut(&Graph, &Model, &RStarPlan) -> Result<Atom>,
    ) -> Result<Atom> {
        if route == SkeletonVertex::OneGraph && !holes.is_empty() {
            return self
                .onegraph_counterterm(skeleton, holes, vakint, depth, closing, project)
                .wrap_err_with(|| {
                    format!("one-graph skeleton route of {}", skeleton.name())
                });
        }
        ensure!(
            skeleton.cuts().is_empty(),
            "skeleton evaluation requires an uncut amplitude"
        );
        let order = skeleton.loop_count() + holes.iter().map(|h| h.row.loops()).sum::<usize>();
        ensure!(
            order <= depth,
            "skeleton order {order} exceeds the requested depth {depth}"
        );
        let rows = holes
            .iter()
            .map(|hole| hole.row.truncated(depth))
            .collect::<Result<Vec<_>>>()?;
        let mut sum = Atom::Zero;
        for (necklace, (term, maps, chains)) in necklace_terms(skeleton, holes, &rows)?
            .into_iter()
            .enumerate()
        {
            // Terminal sink (H11): the roots of this necklace term.
            crate::uv::rstar::sink::begin_necklace(
                necklace,
                &chains
                    .iter()
                    .zip(&rows)
                    .map(|(&(vertex, j), row)| (vertex, row.loops(), j))
                    .collect::<Vec<_>>(),
            );
            let graph = term.to_gamma_loop_graph(None, true)?;
            let provenance =
                crate::uv::rstar::uncontracted::k5::skeleton_provenance(skeleton, &term, &chains)?;
            let mut plan = RStarPlan::with_automatic_edge(&graph, term.model(), &self.settings)?;
            if let Some(cache) = &self.counterterm_cache {
                plan = plan.with_counterterm_cache(cache.clone());
            }
            // Always the dressed scope, as the renormalized route (the plain
            // scope experiment, SKELETON_SCOPE=plain, is withdrawn by the
            // owners' decision: legacy uncontracted lanes are not supported).
            let mut tagged = crate::uv::rstar::uncontracted::k5::scoped(
                None,
                &graph.name,
                closing && plan.closes_root(&graph)?,
                &self.settings,
                || {
                    crate::uv::rstar::expression::in_dressed_scope(|| {
                        crate::uv::rstar::expression::in_skeleton_scope(|| {
                            crate::uv::rstar::uncontracted::k5::in_skeleton_context(provenance, || {
                                project(&graph, term.model(), &plan)
                            })
                        })
                    })
                },
            )?;
            // Terminal sink (H11, R13): the restore is the identity on the
            // captured part (canonical labels only).
            crate::uv::rstar::sink::end_necklace(|atom: &Atom| -> Result<Atom> {
                let mut atom = atom.clone();
                for map in maps.iter().rev() {
                    atom = map.restore_atom(&atom)?;
                }
                Ok(atom)
            })?;
            for map in maps.iter().rev() {
                tagged = map.restore_atom(&tagged)?;
            }
            sum += tagged;
        }
        Ok(sum)
    }

    /// The one-graph skeleton: every hole replaced by one fresh two-valent
    /// vertex carrying `T_F(q) P_h(y_q)` (DESIGN §1), with the relabelings back
    /// to the skeleton frame. `None` when a row is identically zero (the
    /// entry vanishes, as a zero necklace tuple does).
    pub fn onegraph_skeleton(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
    ) -> Result<Option<(FeynmanDiagram, Vec<DiagramRelabeling>, Vec<(usize, usize)>)>> {
        self.onegraph_skeleton_scaled(skeleton, holes, vakint, depth, 1)
    }

    /// [`Self::onegraph_skeleton`] with every tagged line weight x^m
    /// multiplied by `scale^m` (the power split of the two-point rows,
    /// DESIGN §9; scale 1 is the skeleton itself).
    pub(super) fn onegraph_skeleton_scaled(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        scale: i64,
    ) -> Result<Option<(FeynmanDiagram, Vec<DiagramRelabeling>, Vec<(usize, usize)>)>> {
        ensure!(
            skeleton.cuts().is_empty(),
            "skeleton evaluation requires an uncut amplitude"
        );
        let order = skeleton.loop_count() + holes.iter().map(|h| h.row.loops()).sum::<usize>();
        ensure!(
            order <= depth,
            "skeleton order {order} exceeds the requested depth {depth}"
        );
        let rows = holes
            .iter()
            .map(|hole| hole.row.truncated(depth))
            .collect::<Result<Vec<_>>>()?;
        if rows.iter().any(TwoPointRow::is_zero) {
            return Ok(None);
        }
        // The unit bubble (GammaLoop's normalisation, the one every row was
        // built with) at the same depth; its pole K(B).
        let unit = self.unit_scalar_bubble(skeleton, vakint, depth)?;
        let kb = unit.series(GS.dim_epsilon, 0, -1)?.to_atom().expand();
        let mut current = skeleton.clone();
        let mut ids = holes.iter().map(|hole| hole.vertex).collect::<Vec<_>>();
        let mut maps = Vec::new();
        // the tagged vertices (chain[0] of a length-0 chain) for the K5 form
        let mut chains = Vec::<(usize, usize)>::new();
        for (i, row) in rows.iter().enumerate() {
            let vertex = ids[i];
            let [near, _] = current.hole_boundary(vertex)?;
            let q = momentum(near.edge.0);
            let x = (-function!(SPENSO_TAG.dot, &q, &q) / Atom::var(GS.mu_r_sq))
                .pow(-Atom::var(GS.dim_epsilon));
            // lane nocontract (DESIGN §8 of lane-onegraph): each scalar form
            // factor collected by the power m of the line weight x, as
            // Σ_m c_m(ε) x^m (scalar ε arithmetic on the row, through a
            // placeholder symbol for x); the record emitter writes x^m as
            // vakint's marker ep(Q(e, mink(D)), m)
            let placeholder = symbol!("gammalooprs::onegraph_line_weight");
            let y = &unit * Atom::var(placeholder) - &kb;
            let forms = (0..row.field.form_factors())
                .map(|k| {
                    let e = row
                        .coefficients
                        .iter()
                        .map(|values| values[k].clone())
                        .collect::<Vec<_>>();
                    let collected = collect_powers(&row_polynomial(&e, &y, &kb)?.expand(), placeholder)?;
                    Ok(Atom::add_many(
                        collected
                            .into_iter()
                            .map(|(m, c)| if m == 0 { c } else { c * Atom::num(scale).pow(Atom::num(m as i64)) * x.pow(Atom::num(m as i64)) }),
                    ))
                })
                .collect::<Result<Vec<_>>>()?;
            let tensor = hole_tensor(&current, vertex, row.field, &forms)?;
            let tensor = open_slashes(&freshen_insertion_indices(
                &tensor,
                &[
                    NumeratorInterface::export(current.numerator()).0,
                    NumeratorInterface::export(current.projector()).0,
                    NumeratorInterface::export(current.numerator_prefactor()).0,
                ],
            )?)?;
            let carrier = current
                .edges()
                .find(|(id, _, _)| *id == near.edge)
                .ok_or_else(|| eyre!("missing hole edge"))?
                .2
                .particle;
            let replacement = current.hole_necklace(vertex, carrier, 0)?;
            let next = replacement.with_coefficient(&SymbolicTensor::infer(tensor)?)?;
            for id in ids.iter_mut().skip(i + 1) {
                *id = replacement
                    .relabeling
                    .vertex(*id)
                    .ok_or_else(|| eyre!("lost a skeleton hole"))?;
            }
            for chain in &mut chains {
                chain.0 = replacement
                    .relabeling
                    .vertex(VertexId(chain.0))
                    .ok_or_else(|| eyre!("lost a tagged vertex"))?
                    .0;
            }
            chains.push((replacement.coefficient_vertex.0, 0));
            maps.push(replacement.relabeling);
            current = next;
        }
        Ok(Some((current, maps, chains)))
    }

    fn onegraph_counterterm(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        closing: bool,
        mut project: impl FnMut(&Graph, &Model, &RStarPlan) -> Result<Atom>,
    ) -> Result<Atom> {
        let Some((term, maps, chains)) = self.onegraph_skeleton(skeleton, holes, vakint, depth)? else {
            return Ok(Atom::Zero);
        };
        let provenance = crate::uv::rstar::uncontracted::k5::skeleton_provenance(skeleton, &term, &chains)?;
        let graph = term.to_gamma_loop_graph(None, true)?;
        let mut plan = RStarPlan::with_automatic_edge(&graph, term.model(), &self.settings)?;
        if let Some(cache) = &self.counterterm_cache {
            plan = plan.with_counterterm_cache(cache.clone());
        }
        if crate::uv::rstar::plan::uv_children_log() || insertion_identity_log() {
            eprintln!(
                "SKELETON_ONEGRAPH graph={} holes={} orders={:?} depth={depth}",
                skeleton.name(),
                holes.len(),
                holes.iter().map(|h| h.row.loops()).collect::<Vec<_>>()
            );
        }
        let mut tagged = crate::uv::rstar::uncontracted::k5::scoped(
            None,
            &graph.name,
            closing && plan.closes_root(&graph)?,
            &self.settings,
            || {
                // lane nocontract: the one-graph term's records are ordinary
                // root / child / ir-hard records; the tagged vertex is a local
                // vertex factor, its line weights vakint's ep markers
                crate::uv::rstar::expression::in_dressed_scope(|| {
                    crate::uv::rstar::expression::in_skeleton_scope(|| {
                        crate::uv::rstar::uncontracted::k5::in_skeleton_context(provenance, || {
                            project(&graph, term.model(), &plan)
                        })
                    })
                })
            },
        )?;
        for map in maps.iter().rev() {
            tagged = map.restore_atom(&tagged)?;
        }
        Ok(tagged)
    }

    /// The renormalized two-point function of a dressed two-point skeleton
    /// `T` (two external legs of one quantum field) whose holes carry the
    /// given rows, as the closed form factors of its attached-necklace
    /// coefficients: `sum_(j_h) R(T_(j_h)[prod_h e_{h, j_h}])`, each term
    /// computed by the per-graph renormalized-insertion routine and
    /// projected. The result has order `N = loops(T) + sum_h N_h` and is
    /// truncated at `eps^(depth - N + k - 1)` for `e_k`.
    pub fn skeleton_two_point_row(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
    ) -> Result<TwoPointRow> {
        self.skeleton_two_point_row_with(SkeletonVertex::Necklace, skeleton, holes, vakint, depth)
    }

    /// [`Self::skeleton_two_point_row`] on an explicit route. `OneGraph`: the
    /// one-graph skeleton through ONE renormalized two-point evaluation, split
    /// by line-weight power before integration (DESIGN §9).
    pub fn skeleton_two_point_row_with(
        &self,
        route: SkeletonVertex,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
    ) -> Result<TwoPointRow> {
        let order = skeleton.loop_count() + holes.iter().map(|h| h.row.loops()).sum::<usize>();
        ensure!(
            order <= depth,
            "two-point skeleton order {order} exceeds the requested depth {depth}"
        );
        let field = external_field(skeleton)?;
        if route == SkeletonVertex::OneGraph && !holes.is_empty() {
            return self
                .onegraph_two_point_row(skeleton, holes, vakint, depth, order, field)
                .wrap_err_with(|| format!("one-graph two-point row of {}", skeleton.name()));
        }
        let rows = holes
            .iter()
            .map(|hole| hole.row.truncated(depth))
            .collect::<Result<Vec<_>>>()?;
        let mut total = TwoPointRow::zero(field, order);
        for (term, _, chains) in necklace_terms(skeleton, holes, &rows)? {
            let provenance =
                crate::uv::rstar::uncontracted::k5::skeleton_provenance(skeleton, &term, &chains)?;
            let coefficients = crate::uv::rstar::expression::in_skeleton_scope(|| {
                crate::uv::rstar::uncontracted::k5::in_skeleton_context(provenance, || {
                    self.insertion_coefficients(&term, vakint, depth)
                })
            })?;
            let row = project_two_point(&term, &coefficients, depth)?;
            total.add_scaled(&row, &Atom::one())?;
        }
        let mut truncated = total.clone();
        truncated.coefficients = Vec::new();
        for (k, row) in total.coefficients.iter().enumerate() {
            truncated.coefficients.push(
                row.iter()
                    .map(|value| truncate(value, depth as i64 - order as i64 + k as i64 - 1))
                    .collect::<Result<Vec<_>>>()?,
            );
        }
        Ok(truncated)
    }
}

impl PropagatorInsertionEvaluator {
    fn onegraph_two_point_row(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        order: usize,
        field: HoleField,
    ) -> Result<TwoPointRow> {
        // Both external legs at one vertex (the four-gluon seagull): no
        // external momentum enters any loop, every integral is scaleless and
        // the massless two-point function vanishes identically.
        let ends = skeleton
            .edges()
            .filter(|(_, _, edge)| edge.external.is_some())
            .map(|(_, ends, _)| ends.source.or(ends.target))
            .collect::<Vec<_>>();
        if matches!(ends.as_slice(), [Some(a), Some(b)] if a == b) {
            return Ok(TwoPointRow::zero(field, order));
        }
        let powers = holes.iter().map(|h| h.row.loops()).sum::<usize>();
        let mut scaled = Vec::with_capacity(powers + 1);
        for t in 0..=powers {
            match self.onegraph_skeleton_scaled(skeleton, holes, vakint, depth, t as i64)? {
                Some((graph, _, _)) => scaled.push(graph),
                None => return Ok(TwoPointRow::zero(field, order)),
            }
        }
        let term = scaled[1].clone();
        // the records of the row's forest see each tagged vertex as the
        // counterterm route does (skeleton scope, K5 provenance: a vertex
        // whose coefficients carry ε poles is an `ins:` insertion)
        let chains = self
            .onegraph_skeleton_scaled(skeleton, holes, vakint, depth, 1)?
            .map(|(_, _, chains)| chains)
            .unwrap_or_default();
        let provenance =
            crate::uv::rstar::uncontracted::k5::skeleton_provenance(skeleton, &term, &chains)?;
        let coefficients = crate::uv::rstar::expression::in_dressed_scope(|| {
            crate::uv::rstar::expression::in_skeleton_scope(|| {
                crate::uv::rstar::uncontracted::k5::in_skeleton_context(provenance, || {
                    self.renormalized_insertion_core(&term, vakint, depth, Some((order, &scaled)))
                })
            })
        })?;
        let row = project_two_point_order(&term, &coefficients, depth, order)?;
        let mut truncated = TwoPointRow::zero(field, order);
        for (k, values) in row.coefficients.iter().enumerate() {
            truncated.coefficients[k] = values
                .iter()
                .map(|value| truncate(value, depth as i64 - order as i64 + k as i64 - 1))
                .collect::<Result<Vec<_>>>()?;
        }
        Ok(truncated)
    }
}

/// Every necklace replacement graph of a skeleton with the given (already
/// truncated) hole rows, with the relabelings back to the skeleton frame.
/// Tuples containing a zero coefficient are skipped (they annihilate the graph).
fn necklace_terms(
    skeleton: &FeynmanDiagram,
    holes: &[SkeletonHole<'_>],
    rows: &[TwoPointRow],
) -> Result<Vec<(FeynmanDiagram, Vec<DiagramRelabeling>, Vec<(usize, usize)>)>> {
    let choices = rows
        .iter()
        .map(|row| {
            (0..row.coefficients.len())
                .filter(|j| row.coefficients[*j].iter().any(|value| !value.is_zero()))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    if choices.iter().any(|choice| choice.is_empty()) {
        return Ok(Vec::new());
    }
    let mut tuples = vec![Vec::<usize>::new()];
    for choice in &choices {
        tuples = tuples
            .into_iter()
            .flat_map(|tuple| {
                choice.iter().map(move |j| {
                    let mut next = tuple.clone();
                    next.push(*j);
                    next
                })
            })
            .collect();
    }
    let mut terms = Vec::with_capacity(tuples.len());
    for tuple in tuples {
        let mut current = skeleton.clone();
        let mut ids = holes.iter().map(|hole| hole.vertex).collect::<Vec<_>>();
        let mut maps = Vec::new();
        // (coefficient vertex chain[0], chain length) per hole, in the term
        let mut chains = Vec::<(usize, usize)>::new();
        for (i, (&j, row)) in tuple.iter().zip(rows).enumerate() {
            let vertex = ids[i];
            let tensor = hole_tensor(&current, vertex, row.field, &row.coefficients[j])?;
            let tensor = open_slashes(&freshen_insertion_indices(
                &tensor,
                &[
                    NumeratorInterface::export(current.numerator()).0,
                    NumeratorInterface::export(current.projector()).0,
                    NumeratorInterface::export(current.numerator_prefactor()).0,
                ],
            )?)?;
            let [near, _] = current.hole_boundary(vertex)?;
            let carrier = current
                .edges()
                .find(|(id, _, _)| *id == near.edge)
                .ok_or_else(|| eyre!("missing hole edge"))?
                .2
                .particle;
            let replacement = current.hole_necklace(vertex, carrier, j)?;
            let next = replacement.with_coefficient(&SymbolicTensor::infer(tensor)?)?;
            for id in ids.iter_mut().skip(i + 1) {
                *id = replacement
                    .relabeling
                    .vertex(*id)
                    .ok_or_else(|| eyre!("lost a skeleton hole"))?;
            }
            for chain in &mut chains {
                chain.0 = replacement
                    .relabeling
                    .vertex(VertexId(chain.0))
                    .ok_or_else(|| eyre!("lost a necklace coefficient vertex"))?
                    .0;
            }
            chains.push((replacement.coefficient_vertex.0, j));
            maps.push(replacement.relabeling);
            current = next;
        }
        terms.push((current, maps, chains));
    }
    Ok(terms)
}

/// The quantum field of a two-point graph's external legs.
fn external_field(graph: &FeynmanDiagram) -> Result<HoleField> {
    let mut fields = graph
        .edges()
        .filter(|(_, _, edge)| edge.external.is_some())
        .map(|(_, _, edge)| HoleField::of_particle(graph.model().particle_by_id(edge.particle)?))
        .collect::<Result<Vec<_>>>()?;
    fields.dedup();
    ensure!(
        fields.len() == 1,
        "a two-point function needs two external legs of one field, found {fields:?}"
    );
    Ok(fields[0])
}

/// Project open-tensor coefficients `e_j` of a two-point graph on their
/// closed form factors (formulas of `integrate_propagator_closed`), each
/// truncated at `eps^(depth - N + j - 1)` with `N` the graph's loop count.
pub(super) fn project_two_point(
    graph: &FeynmanDiagram,
    coefficients: &[Atom],
    depth: usize,
) -> Result<TwoPointRow> {
    project_two_point_order(graph, coefficients, depth, graph.loop_count())
}

/// [`project_two_point`] of a graph of order `order` (its loops plus the
/// orders of its tagged vertices): `e_j` truncated at `eps^(depth - order + j - 1)`.
pub(super) fn project_two_point_order(
    graph: &FeynmanDiagram,
    coefficients: &[Atom],
    depth: usize,
    order: usize,
) -> Result<TwoPointRow> {
    let _kind = idenso::strict::kind_guard("twopoint_row");
    let _site = idenso::strict::site_guard("twopoint_projection");
    let field = external_field(graph)?;
    let gl = graph.to_gamma_loop_graph(None, true)?;
    let boundary = gl.external_filter::<SuBitGraph>();
    let (external, _) = RStarIntegrand::physical_external_routing(&gl, &boundary)?;
    let external = usize::from(external);
    let shape = super::super::propagator::insertion_shape(&gl)?
        .map_err(|reason| eyre!("two-point graph {} has no closed form: {reason}", graph.name()))?;
    let n = order as i64;
    let p2_symbol = symbol!("gammalooprs::skeleton_projection_p2");
    let p2 = Atom::var(p2_symbol);
    let d = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
    let scalar = |value: Atom| -> Result<Atom> {
        // dot(p, p) -> p2, dim -> 4 - 2 eps; the momentum must be gone.
        let value = value
            .replace(function!(SPENSO_TAG.dot, function!(GS.emr_mom, external, W_.x___), function!(GS.emr_mom, external, W_.y___)))
            .with(p2.clone())
            .replace(Atom::var(GS.dim))
            .with(d.clone())
            .expand();
        ensure!(
            !value.contains_symbol(GS.emr_mom) && !value.contains_symbol(p2_symbol),
            "two-point projection of {} retains its momentum: {value}",
            graph.name()
        );
        Ok(value)
    };
    let p = momentum(external);
    let mut rows = Vec::with_capacity(coefficients.len());
    for (j, coefficient) in coefficients.iter().enumerate() {
        let top = depth as i64 - n + j as i64 - 1;
        if coefficient.is_zero() {
            rows.push(vec![Atom::Zero; field.form_factors()]);
            continue;
        }
        let row = match (field, &shape) {
            (HoleField::Gluon, super::super::propagator::InsertionShape::Gluon { slots: [mu, nu] }) => {
                let s1 = contract(&(coefficient * ETS.metric(mu, nu)))?;
                let s2 = contract(
                    &(coefficient * function!(GS.emr_mom, external, mu) * function!(GS.emr_mom, external, nu)),
                )?;
                let s1 = s1.replace(function!(SPENSO_TAG.dot, function!(GS.emr_mom, external, W_.x___), function!(GS.emr_mom, external, W_.y___))).with(p2.clone());
                let s2 = s2.replace(function!(SPENSO_TAG.dot, function!(GS.emr_mom, external, W_.x___), function!(GS.emr_mom, external, W_.y___))).with(p2.clone());
                let a = (&s1 - &s2 / &p2) / ((&d - 1) * &p2);
                let b = (&d * &s2 / &p2 - &s1) / ((&d - 1) * &p2);
                vec![scalar(a)?, scalar(b)?]
            }
            (HoleField::Ghost, super::super::propagator::InsertionShape::Scalar) => {
                let s = coefficient.replace(function!(SPENSO_TAG.dot, function!(GS.emr_mom, external, W_.x___), function!(GS.emr_mom, external, W_.y___))).with(p2.clone());
                vec![scalar(s / &p2)?]
            }
            (
                HoleField::Quark,
                super::super::propagator::InsertionShape::Quark {
                    row,
                    column,
                    trace_of_one,
                },
            ) => {
                // Convention of `hole_tensor`: the row index sits on the
                // outgoing quark line. Check it on this graph's boundary.
                let owner = |slot: &Atom| -> Option<usize> {
                    let mut found = None;
                    slot.visitor(&mut |view| {
                        if let AtomView::Fun(f) = view
                            && f.get_symbol() == feynkit_graph::symbols::hedge_index()
                            && let Ok(h) = i64::try_from(f.get(0))
                        {
                            found = Some(h as usize);
                        }
                        found.is_none()
                    });
                    found
                };
                let outgoing = graph
                    .edges()
                    .filter_map(|(id, _, edge)| {
                        let leg = edge.external.as_ref()?;
                        let endpoint = match leg.state {
                            feynkit_graph::ExternalState::Outgoing => DiagramEndpoint::Source,
                            _ => return None,
                        };
                        graph.half_edge_id(DiagramHalfEdge { edge: id, endpoint }).map(|h| h.0)
                    })
                    .collect::<Vec<_>>();
                ensure!(
                    owner(row).is_some_and(|h| outgoing.contains(&h)),
                    "quark two-point graph {}: the gamma row slot {row} is not on the outgoing leg ({outgoing:?})",
                    graph.name()
                );
                let s = contract(&(function!(idenso::dirac::AGS.gamma, column, row, &p) * coefficient))?;
                let s = s.replace(function!(SPENSO_TAG.dot, function!(GS.emr_mom, external, W_.x___), function!(GS.emr_mom, external, W_.y___))).with(p2.clone());
                let trace = trace_of_one.replace(Atom::var(GS.dim)).with(d.clone());
                vec![scalar(s / (trace * &p2))?]
            }
            (field, shape) => {
                return Err(eyre!(
                    "two-point graph {} of field {field:?} has shape {}",
                    graph.name(),
                    shape.kind()
                ));
            }
        };
        rows.push(
            row.into_iter()
                .map(|value| truncate(&crate::uv::approx::integrated::Integrated::regulated_for_expansion(&value, "skeleton_projection")?.into_owned(), top))
                .collect::<Result<Vec<_>>>()?,
        );
    }
    Ok(TwoPointRow {
        field,
        coefficients: rows,
    })
}

/// Every tagged line weight `(…)^(−mε)` (m a positive integer) of `atom`
/// multiplied by `t^m` (lane-onegraph DESIGN §9: the power split of a
/// two-point row before integration). Nothing else is touched.
pub(crate) fn scale_line_weights(atom: &Atom, t: i64) -> Atom {
    let eps = Atom::var(GS.dim_epsilon);
    atom.replace_map(|view, _, out| {
        let AtomView::Pow(power) = view else { return };
        let (_, exponent) = power.get_base_exp();
        if !exponent.contains_symbol(GS.dim_epsilon) {
            return;
        }
        let m = (exponent.to_owned() / -&eps).expand();
        let Ok(m) = i64::try_from(m.as_view()) else { return };
        if m < 1 {
            return;
        }
        **out = Atom::num(t).pow(Atom::num(m)) * view.to_owned();
    })
}

/// The coefficients `P_0 .. P_M` of the polynomial `P(t) = Σ_m P_m t^m` from
/// its values `values[i] = P(i)` at `t = 0 .. M` (exact Lagrange inversion).
pub(crate) fn power_parts(values: &[Atom]) -> Vec<Atom> {
    let n = values.len();
    let mut parts = vec![Atom::Zero; n];
    for (i, value) in values.iter().enumerate() {
        // L_i(t) = Π_{j != i} (t − j) / (i − j), as coefficients in t
        let mut basis = vec![Atom::num(1)];
        for j in (0..n).filter(|j| *j != i) {
            let scale = Atom::num(1) / Atom::num(i as i64 - j as i64);
            let mut next = vec![Atom::Zero; basis.len() + 1];
            for (k, c) in basis.iter().enumerate() {
                next[k] = &next[k] - c * Atom::num(j as i64) * &scale;
                next[k + 1] = &next[k + 1] + c * &scale;
            }
            basis = next;
        }
        for (m, c) in basis.iter().enumerate() {
            if !c.is_zero() {
                parts[m] = &parts[m] + c * value;
            }
        }
    }
    parts
}
