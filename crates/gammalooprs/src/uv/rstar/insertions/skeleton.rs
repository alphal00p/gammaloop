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
//! them in the hole's own frame. Evaluation (lane-onegraph): ONE graph per
//! skeleton — each hole one two-valent vertex whose rule is its complete row
//! `T_F(q) Σ_j d_j y^j`, `y = B (−q²/μ²)^(−ε) − K(B)`, written per power as
//! `Σ_m c_m(ε) x^m` with `x = (−q²/μ²)^(−ε)` (vakint's line marker
//! `ep(q, m)` in the records), through one R* evaluation for counterterms and
//! one renormalized two-point evaluation (split by `m` before integration)
//! for the rows of the next level.
use super::*;
use crate::uv::lorentz::ensure_conventional;
use eyre::bail;
use symbolica::id::Replacement;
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

    /// Number of closed form factors per necklace degree of a TWO-FORM-FACTOR
    /// row (the tensor width of a tagged vertex): gluon `[a, b]`, ghost and
    /// quark `[A]`. A metric-only gluon row ([`GluonRowProjection::Metric`])
    /// stores one form factor ([`Self::row_width`]).
    pub fn form_factors(self) -> usize {
        match self {
            Self::Gluon => 2,
            Self::Ghost | Self::Quark => 1,
        }
    }

    /// The stored width of a row of this field computed under `projection`:
    /// a gluon row from the metric trace alone has ONE form factor `a` (the
    /// level's sum is transverse, `b = −a`); under the validation switch
    /// [`GluonRowProjection::Both`] two, `[a, b]`. Ghost and quark: one.
    pub fn row_width(self, projection: GluonRowProjection) -> usize {
        match (self, projection) {
            (Self::Gluon, GluonRowProjection::Both) => 2,
            _ => 1,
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

/// How a GLUON two-point row is projected (owners: "I'd take metric only, with
/// the longitudinal pass kept as a switch for validation runs"; "I though the
/// gluon was transversal, do we need both?"). Ghost and quark rows ignore it.
///
/// - `Metric` (the default): every row term is closed by the metric trace
///   alone; per term `a = s1 / ((d − 1) q²)` with `d = 4 − 2ε`, the
///   normalisation INSIDE K (δ = −K[total] acts on `a`). Per graph this is
///   `ã = a + (a + b)/(d − 1)`; only the SUM over a level is transverse, so the
///   summed row's `a` equals the two-form-factor row's `a` while a member's
///   value does not. The row stores ONE form factor per order, and a tagged
///   vertex reads it as `a (q² g^{μν} − q^μ q^ν)`.
/// - `Both` (validation): metric and longitudinal closures, `[a, b]` per order;
///   the consumer checks `a + b = 0` on the summed row.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, Hash)]
pub enum GluonRowProjection {
    #[default]
    Metric,
    Both,
}

impl GluonRowProjection {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Metric => "metric",
            Self::Both => "both",
        }
    }
}

/// Closed form factors of an attached-necklace coefficient vector:
/// `coefficients[j]` holds `[a_j, b_j]` (gluon, two form factors), `[a_j]`
/// (gluon from the metric trace alone, [`GluonRowProjection::Metric`]: the
/// tensor is `a (q² g − q q)`) or `[A_j]` (ghost, quark).
/// Entries are Laurent-free polynomials in epsilon (any eps-free scalar
/// symbols, e.g. colour invariants and nf, may multiply them).
///
/// Review 12 finding 10: the row's DEPTH travels with it as data. A row of
/// order `N` at depth `D` knows `e_j` through `eps^(D - N + j - 1)` and no
/// further (the first unknown order is `D - N + j`); it serves every parent of
/// depth `<= D` and is refused by a deeper one ([`Self::truncated`], with the
/// row's identity and both depths). The depth is part of the row's content
/// ([`Self::content_sha256`]; equality compares it); the identity
/// ([`Self::origin`], where it came from) is not. The fields are private: a
/// row is built only through [`Self::new`] / [`Self::zero`], which state the
/// depth and check the certified range.
#[derive(Clone, Debug)]
pub struct TwoPointRow {
    field: HoleField,
    depth: usize,
    coefficients: Vec<Vec<Atom>>,
    origin: Option<String>,
}

/// The depth two-point rows are computed and stored at (owners, 2026-11-26:
/// "The ladder should have always been run for 6-loop support" / "You can
/// store the two-points at higher depths"; target 7 for levels 1–4).
pub const ROW_STORE_DEPTH: usize = 7;

impl PartialEq for TwoPointRow {
    fn eq(&self, other: &Self) -> bool {
        self.field == other.field && self.depth == other.depth && self.coefficients == other.coefficients
    }
}

/// The content digest of a two-point row from its depth and its canonical
/// coefficient text (the JSON list of lists of canonical strings that
/// [`TwoPointRow::coefficients_json`] writes): `sha256("twopoint-row/v2\ndepth
/// <D>\n<text>")`. One definition for GammaLoop and the ladder's store.
pub fn twopoint_row_sha256(depth: usize, coefficients_json: &str) -> String {
    use sha2::{Digest, Sha256};
    let mut hasher = Sha256::new();
    hasher.update(format!("twopoint-row/v2\ndepth {depth}\n").as_bytes());
    hasher.update(coefficients_json.as_bytes());
    hasher
        .finalize()
        .iter()
        .map(|b| format!("{b:02x}"))
        .collect()
}

impl TwoPointRow {
    /// The zero row of order `loops` at depth `depth` (exactly zero, labelled
    /// with the depth it is consumed at).
    pub fn zero(field: HoleField, loops: usize, depth: usize) -> Self {
        Self::zero_projected(field, GluonRowProjection::Both, loops, depth)
    }

    /// The zero row of a row computed under `projection` (its width is
    /// [`HoleField::row_width`]: a metric gluon row has one form factor).
    pub fn zero_projected(field: HoleField, projection: GluonRowProjection, loops: usize, depth: usize) -> Self {
        Self {
            field,
            depth,
            coefficients: vec![vec![Atom::Zero; field.row_width(projection)]; loops + 1],
            origin: None,
        }
    }

    /// The zero row of the same field, width, order and depth as `self`.
    pub fn zero_like(&self) -> Self {
        Self {
            field: self.field,
            depth: self.depth,
            coefficients: vec![vec![Atom::Zero; self.width()]; self.coefficients.len()],
            origin: None,
        }
    }

    /// Form factors per order: 2 for a two-form-factor gluon row, 1 otherwise.
    pub fn width(&self) -> usize {
        self.coefficients.first().map_or(self.field.form_factors(), Vec::len)
    }

    /// Whether this is a gluon row from the metric trace alone (one form
    /// factor `a`, transverse by construction of the level's sum, not checked).
    pub fn is_metric(&self) -> bool {
        self.field == HoleField::Gluon && self.width() == 1
    }

    /// The form factor `k` of the tensor a tagged vertex builds (width
    /// [`HoleField::form_factors`]) at order `j`: a metric gluon row gives
    /// `[a, −a]`, i.e. `a (q² g − q q)`, the same tensor as a two-form-factor
    /// row whose sum is transverse.
    pub fn tensor_form_factor(&self, j: usize, k: usize) -> Atom {
        if self.is_metric() && k == 1 {
            (-&self.coefficients[j][0]).expand()
        } else {
            self.coefficients[j][k].clone()
        }
    }

    /// A row of `field` at depth `depth`: `loops + 1` coefficient vectors of
    /// the field's width, each `e_j` a polynomial in ε with powers in
    /// `0..=depth - N + j - 1` only (no pole, nothing beyond what the depth
    /// certifies). A row cannot state more than it holds beyond that: its
    /// producer (vakint) refuses unknown master orders.
    ///
    /// Review 16 finding 4: every coefficient is read, and stored, after the
    /// scalar dimension is continued, D → 4 − 2ε ([`continued`]: lane-sink2's
    /// `sink::continue_dimension`, a representation slot stays a label), so a
    /// pole spelled in D (`−2/(D−4)` = 1/ε) is refused like 1/ε; a row without
    /// D (every row the ladder computes) is unchanged byte for byte.
    pub fn new(field: HoleField, depth: usize, coefficients: Vec<Vec<Atom>>) -> Result<Self> {
        ensure!(!coefficients.is_empty(), "a {} two-point row needs at least e_0", field.label());
        let coefficients = coefficients
            .into_iter()
            .map(|row| row.iter().map(continued).collect::<Vec<_>>())
            .collect::<Vec<_>>();
        let n = coefficients.len() as i64 - 1;
        ensure!(
            depth as i64 >= n,
            "a {n}-loop {} two-point row cannot have depth {depth} below its order",
            field.label()
        );
        // a gluon row has two form factors [a, b] or, from the metric trace
        // alone, one [a]; every order the same width
        let width = coefficients[0].len();
        ensure!(
            width == field.form_factors() || width == field.row_width(GluonRowProjection::Metric),
            "{n}-loop {} row: {width} form factors, expected {}",
            field.label(),
            if field == HoleField::Gluon { "2 (a, b) or 1 (metric: a)" } else { "1" }
        );
        for (j, row) in coefficients.iter().enumerate() {
            ensure!(
                row.len() == width,
                "{n}-loop {} row: e_{j} has {} form factors, e_0 has {width}",
                field.label(),
                row.len(),
            );
            let top = depth as i64 - n + j as i64 - 1;
            for value in row {
                let powers = eps_powers(value).wrap_err_with(|| {
                    format!(
                        "{n}-loop {} row: e_{j} after D → 4 − 2ε is not a polynomial in ε (ε valuation {})",
                        field.label(),
                        valuation_text(value)
                    )
                })?;
                for power in powers {
                    ensure!(
                        (0..=top).contains(&power),
                        "{n}-loop {} row: e_{j} has an ε^{power} term outside ε^0..ε^{top} (depth {depth})",
                        field.label()
                    );
                }
            }
        }
        Ok(Self { field, depth, coefficients, origin: None })
    }

    /// The same row with its identity (a store id and digest, a graph name):
    /// named by every refusal. Not part of the content.
    pub fn with_origin(mut self, origin: impl Into<String>) -> Self {
        self.origin = Some(origin.into());
        self
    }

    pub fn field(&self) -> HoleField {
        self.field
    }

    /// The parent depth the coefficients are exact for (see the type).
    pub fn depth(&self) -> usize {
        self.depth
    }

    pub fn coefficients(&self) -> &[Vec<Atom>] {
        &self.coefficients
    }

    pub fn origin(&self) -> Option<&str> {
        self.origin.as_deref()
    }

    /// "<origin> (<N>-loop <field> row, depth <D>)", for refusals.
    pub fn identity(&self) -> String {
        format!(
            "{}({}-loop {} row, depth {})",
            self.origin.as_deref().map(|o| format!("{o} ")).unwrap_or_default(),
            self.loops(),
            self.field.label(),
            self.depth
        )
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

    /// The canonical coefficient text (JSON list of lists of canonical strings).
    pub fn coefficients_json(&self) -> String {
        serde_json::to_string(
            &self
                .coefficients
                .iter()
                .map(|ff| ff.iter().map(|a| a.to_canonical_string()).collect::<Vec<_>>())
                .collect::<Vec<_>>(),
        )
        .expect("a list of strings serialises")
    }

    /// Every coefficient mapped by the substitution `rules` (a fixed list:
    /// deterministic, the same for every coefficient and every call — review 16
    /// finding 4 removed the stateful closure) ε-COEFFICIENT BY ε-COEFFICIENT:
    /// the ε-free coefficient of each ε^k is substituted and must stay ε-free
    /// after D → 4 − 2ε, so the map cannot move a term across the declared range
    /// and the depth label stays true (review 14 finding 6: a factor 1/ε turned
    /// e_1 = ε and its completion ε + ε^7 into 1 and 1 + ε^6, which differ inside
    /// depth 7, while both kept D7; review 16 finding 4: the same with the factor
    /// spelled −2/(D−4)). Depth and identity kept; the certified range checked again.
    pub fn map_coefficients(&self, rules: &[Replacement]) -> Result<Self> {
        let map = |value: &Atom| -> Result<Atom> {
            if value.is_zero() {
                return Ok(Atom::Zero);
            }
            let parts = collect_powers(&value.expand(), GS.dim_epsilon)
                .wrap_err_with(|| format!("a two-point row coefficient that is not a polynomial in ε: {value}"))?;
            let mut out = Vec::with_capacity(parts.len());
            for (k, c) in parts {
                let mapped = continued(&c.replace_multiple(rules).expand());
                ensure!(
                    !mapped.contains_symbol(GS.dim_epsilon),
                    "a two-point row map must keep ε-free coefficients ε-free after D → 4 − 2ε (it would change what \
                     the depth label certifies): {c} -> {mapped} (ε valuation {})",
                    valuation_text(&mapped)
                );
                out.push(mapped * Atom::var(GS.dim_epsilon).pow(Atom::num(k as i64)));
            }
            Ok(Atom::add_many(out.iter()).expand())
        };
        let coefficients = self
            .coefficients
            .iter()
            .map(|row| row.iter().map(map).collect::<Result<Vec<_>>>())
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            origin: self.origin.clone(),
            ..Self::new(self.field, self.depth, coefficients)?
        })
    }

    /// The row's content digest: depth and coefficients ([`twopoint_row_sha256`]).
    pub fn content_sha256(&self) -> String {
        twopoint_row_sha256(self.depth, &self.coefficients_json())
    }

    /// `self += weight * other` (`other` may have fewer necklace degrees; both
    /// rows must have the same depth: a sum is only as deep as its shallowest
    /// term, and a silent lowering would hide it).
    pub fn add_scaled(&mut self, other: &Self, weight: &Atom) -> Result<()> {
        ensure!(self.field == other.field, "adding two-point rows of different fields");
        ensure!(
            self.width() == other.width(),
            "adding the two-point row {} with {} form factors to a sum with {}: refused (a metric-only gluon row \
             and a two-form-factor row do not mix)",
            other.identity(),
            other.width(),
            self.width()
        );
        // review 14 finding 6: the depth label survives a sum only with ε-free
        // weights (an ε-dependent weight moves known and unknown orders across
        // the declared range); an ε-dependent weight is a hard error
        // review 16 finding 4: the weight is read after D → 4 − 2ε (a pole spelled
        // −2/(D−4) is 1/ε) and used in that form
        let weight = &continued(weight);
        ensure!(
            !weight.contains_symbol(GS.dim_epsilon),
            "adding the two-point row {} with an ε-dependent weight {weight} after D → 4 − 2ε (ε valuation {}): \
             refused (the depth label would not survive it)",
            other.identity(),
            valuation_text(weight)
        );
        ensure!(
            other.coefficients.len() <= self.coefficients.len(),
            "adding a two-point row of higher order"
        );
        ensure!(
            self.depth == other.depth,
            "adding the two-point row {} to a sum of depth {}: refused (rows of different depths)",
            other.identity(),
            self.depth
        );
        for (mine, theirs) in self.coefficients.iter_mut().zip(&other.coefficients) {
            for (a, b) in mine.iter_mut().zip(theirs) {
                *a = (&*a + weight * b).expand();
            }
        }
        Ok(())
    }

    /// The row a parent of `depth` loops consumes: `e_j` truncated at
    /// `eps^(depth - N + j - 1)`, labelled `depth`. A parent deeper than the
    /// row is REFUSED (review 12 finding 10), naming the row and both depths:
    /// the coefficients it would need are not known, and a truncation that
    /// leaves the row unchanged (or a zero prefix that reads as an exact zero)
    /// would hide that.
    pub fn truncated(&self, depth: usize) -> Result<Self> {
        ensure!(
            depth <= self.depth,
            "two-point row {} consumed by a parent of depth {depth}: the parent needs e_j through \
             eps^({depth}-{n}+j-1), the row knows them through eps^({}-{n}+j-1) only: refused",
            self.identity(),
            self.depth,
            n = self.loops()
        );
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
            depth,
            coefficients,
            origin: self.origin.clone(),
        })
    }
}

/// `value` after the scalar dimension is continued, D → 4 − 2ε, expanded
/// (review 16 finding 4; lane-sink2's `sink::continue_dimension`, the rule of
/// the certificate producer, R16-1: a representation slot `mink(D, i)` stays a
/// label). The identity for a value without D.
fn continued(value: &Atom) -> Atom {
    if value.contains_symbol(GS.dim) {
        crate::uv::rstar::sink::continue_dimension(value.as_view(), GS.dim, GS.dim_epsilon).expand()
    } else {
        value.clone()
    }
}

/// lane-sink2's exact ε valuation (`sink::eps_valuation`, rational normal
/// form) of a refused value, for the refusal text.
fn valuation_text(value: &Atom) -> String {
    match crate::uv::rstar::sink::eps_valuation(value, GS.dim_epsilon, "two-point row") {
        Ok(Some(v)) if v < 0 => format!("{v}: a pole"),
        Ok(Some(v)) => v.to_string(),
        Ok(None) => "none (zero)".into(),
        Err(e) => format!("not valued: {e}"),
    }
}

/// The powers of ε of the terms of a scalar polynomial in ε.
fn eps_powers(value: &Atom) -> Result<Vec<i64>> {
    if value.is_zero() {
        return Ok(Vec::new());
    }
    Ok(collect_powers(&value.expand(), GS.dim_epsilon)
        .wrap_err_with(|| format!("a two-point row coefficient that is not a polynomial in ε: {value}"))?
        .into_iter()
        .map(|(m, _)| m as i64)
        .collect())
}

/// The prefix of the static insertion scalars ([`static_scalar`]).
pub const STATIC_SCALAR_PREFIX: &str = "gammalooprs::rsigma_";

/// One static insertion scalar: `ε^(−pole) × series` is the coefficient c_m of
/// a hole's vertex (series a polynomial in ε with powers >= 0), exact through
/// ε^exact_through (the hole's certified order).
#[derive(Clone, Debug, PartialEq)]
pub struct StaticScalar {
    pub series: Atom,
    pub pole: u32,
    pub exact_through: i64,
}

/// Content-addressed: the name is a digest of (series, pole), so a name always
/// means the same scalar (no reentrancy hazard: an entry is never overwritten
/// with another value; cache and store keys that contain the name stay distinct).
static STATIC_SCALARS: std::sync::LazyLock<std::sync::RwLock<std::collections::HashMap<Symbol, StaticScalar>>> =
    std::sync::LazyLock::new(Default::default);

/// The lowest power of ε of a Laurent polynomial in ε (`None` for zero).
pub fn laurent_valuation(value: &Atom) -> Result<Option<i64>> {
    let expanded = value.expand();
    if expanded.is_zero() {
        return Ok(None);
    }
    let terms = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ => vec![expanded.clone()],
    };
    let eps = GS.dim_epsilon;
    let mut least: Option<i64> = None;
    for term in terms {
        let factors = match term.as_view() {
            AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
            _ => vec![term.clone()],
        };
        let mut power = 0i64;
        for factor in factors {
            match factor.as_view() {
                AtomView::Var(v) if v.get_symbol() == eps => power += 1,
                AtomView::Pow(p) if matches!(p.get_base(), AtomView::Var(v) if v.get_symbol() == eps) => {
                    power += i64::try_from(p.get_exp())
                        .map_err(|_| eyre!("a non-integer power of ε in a static insertion scalar: {term}"))?;
                }
                _ => ensure!(
                    !factor.contains_symbol(eps),
                    "ε inside a non-polynomial factor of a static insertion scalar: {factor}"
                ),
            }
        }
        least = Some(least.map_or(power, |l| l.min(power)));
    }
    Ok(least)
}

/// The static scalar of a vertex coefficient `c`: `ε^(−p) C` with `C` an opaque
/// ε-free symbol standing for `ε^p c` (p = the pole order of c, written out so
/// that vakint's insertion pole order and depth raise, and the depth bound of
/// the record's factors, read it as before), registered with its exact-through
/// order. A zero `c` is refused (a bounded zero, review 16 finding 2).
pub fn static_scalar(c: &Atom, exact_through: i64) -> Result<Atom> {
    use sha2::{Digest, Sha256};
    // review 16 finding 2: a zero coefficient is never turned into a scalar
    // (the caller drops a zero part beside nonzero ones, or refuses the hole)
    let Some(valuation) = laurent_valuation(c)? else {
        bail!("a static insertion scalar of a zero coefficient (a bounded zero, review 16 finding 2)");
    };
    let pole = u32::try_from((-valuation).max(0)).map_err(|_| eyre!("a static insertion scalar's pole order overflows"))?;
    let eps = Atom::var(GS.dim_epsilon);
    let series = (c * eps.pow(Atom::num(i64::from(pole)))).expand();
    let digest = Sha256::digest(format!("{}|{pole}", series.to_canonical_string()).as_bytes());
    let name = format!("{STATIC_SCALAR_PREFIX}{}", digest.iter().take(10).map(|b| format!("{b:02x}")).collect::<String>());
    let symbol = symbol!(&name);
    let entry = StaticScalar { series, pole, exact_through };
    {
        let mut table = STATIC_SCALARS.write().map_err(|_| eyre!("the static insertion scalar table is poisoned"))?;
        match table.get(&symbol) {
            // the same scalar requested with another certified order keeps the smaller one
            Some(known) if known.series == entry.series && known.pole == entry.pole => {
                if entry.exact_through < known.exact_through {
                    table.insert(symbol, entry);
                }
            }
            Some(known) => {
                return Err(eyre!("static insertion scalar {name}: two different series ({} and {})", known.series, entry.series));
            }
            None => {
                table.insert(symbol, entry);
            }
        }
    }
    Ok(eps.pow(Atom::num(-i64::from(pole))) * Atom::var(symbol))
}

/// A row coefficient split by its colour and flavour monomials: `c = Σ_κ κ c_κ`
/// with `κ` a monomial in the `beta::` symbols (the colour invariants and n_f
/// the sink partitions captures by) and `c_κ` free of them (lane-rows2, the
/// owner's form). Zero parts are dropped.
pub fn colour_monomials(c: &Atom) -> Vec<(Atom, Atom)> {
    let is_colour = |view: AtomView<'_>| match view {
        AtomView::Var(v) => v.get_symbol().get_namespace() == "beta",
        AtomView::Pow(p) => {
            matches!(p.get_base(), AtomView::Var(v) if v.get_symbol().get_namespace() == "beta")
                && matches!(p.get_exp(), AtomView::Num(_))
        }
        _ => false,
    };
    let expanded = c.expand();
    let terms = match expanded.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ if expanded.is_zero() => Vec::new(),
        _ => vec![expanded.clone()],
    };
    let mut parts = std::collections::BTreeMap::<String, (Atom, Vec<Atom>)>::new();
    for term in terms {
        let factors = match term.as_view() {
            AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
            _ => vec![term.clone()],
        };
        let (mut monomial, mut rest) = (Atom::num(1), Atom::num(1));
        for f in factors {
            if is_colour(f.as_view()) {
                monomial = monomial * f;
            } else {
                rest = rest * f;
            }
        }
        parts
            .entry(monomial.to_canonical_string())
            .or_insert_with(|| (monomial, Vec::new()))
            .1
            .push(rest);
    }
    parts
        .into_values()
        .map(|(monomial, rests)| (monomial, Atom::add_many(rests.iter()).expand()))
        .filter(|(_, part)| !part.is_zero())
        .collect()
}

/// The static scalars a value or record factor mentions.
pub fn static_scalars_in(value: &Atom) -> Vec<Symbol> {
    let mut found = std::collections::BTreeSet::new();
    value.visitor(&mut |part| {
        if let AtomView::Var(v) = part
            && v.get_symbol().get_name().starts_with(STATIC_SCALAR_PREFIX)
        {
            found.insert(v.get_symbol());
        }
        true
    });
    found.into_iter().collect()
}

/// The data of a static scalar (its series, pole order and exact-through order).
pub fn static_scalar_data(symbol: Symbol) -> Result<StaticScalar> {
    STATIC_SCALARS
        .read()
        .map_err(|_| eyre!("the static insertion scalar table is poisoned"))?
        .get(&symbol)
        .cloned()
        .ok_or_else(|| eyre!("unknown static insertion scalar {}", symbol.get_name()))
}

/// Every static scalar of `value` replaced by its series (`C -> ε^p c`), expanded,
/// and, when `truncate_at` is given, truncated at that ε order (the joint cut of
/// several insertions: the record's own truncation order, see vakint's
/// `insertion_truncation_target`). A value without static scalars is returned as is.
///
/// With `truncate_at` the product of the substituted series is truncated while it
/// is multiplied ([`restore_static_scalars_truncated`], lane-wf2): the result is the
/// same atom (byte for byte) as substituting, expanding the whole product and then
/// dropping the orders above the cut, provided no ε-free series coefficient or value
/// factor is a sum or a power of a sum (such inputs take the expanded route) ([`restore_static_scalars_expanded`]), which
/// stays the route without `truncate_at` and for a value of another shape.
pub fn restore_static_scalars(value: &Atom, truncate_at: Option<i64>) -> Result<Atom> {
    let symbols = static_scalars_in(value);
    if symbols.is_empty() {
        return Ok(value.clone());
    }
    if let Some(top) = truncate_at
        && let Some(out) = restore_static_scalars_truncated(value, &symbols, top)?
    {
        return Ok(out);
    }
    restore_static_scalars_expanded(value, &symbols, truncate_at)
}

/// The scalars substituted, the WHOLE product expanded, then (with `truncate_at`)
/// the orders above the cut dropped: the reference route (the only one before
/// lane-wf2), kept unchanged for `truncate_at = None` and as the fallback.
fn restore_static_scalars_expanded(value: &Atom, symbols: &[Symbol], truncate_at: Option<i64>) -> Result<Atom> {
    let mut out = value.clone();
    for &symbol in symbols {
        let data = static_scalar_data(symbol)?;
        out = out.replace(Atom::var(symbol)).with(data.series);
    }
    let out = out.expand();
    match truncate_at {
        Some(top) if !out.is_zero() => drop_explicit_eps_above(&out, top),
        _ => Ok(out),
    }
}

/// The ε-free coefficients of a static scalar's series by explicit power of ε
/// (nonzero only); `None` when the series is not of that form (ε elsewhere, or a
/// static scalar inside it).
fn scalar_series_orders(series: &Atom) -> Option<std::collections::BTreeMap<i64, Atom>> {
    let eps = GS.dim_epsilon;
    let expanded = series.expand();
    let mut by_power = std::collections::BTreeMap::<i64, Vec<Atom>>::new();
    for term in sum_terms(&expanded) {
        let mut power = 0_i64;
        let mut rest = Vec::new();
        for factor in product_factors(&term) {
            match explicit_eps_power(&factor, eps) {
                ExplicitEps::Power(n) => power += n,
                ExplicitEps::NotInteger => return None,
                ExplicitEps::None => {
                    if factor.contains_symbol(eps) || !static_scalars_in(&factor).is_empty() || sum_power(&factor) {
                        return None;
                    }
                    rest.push(factor);
                }
            }
        }
        by_power.entry(power).or_default().push(Atom::mul_many(rest.iter()));
    }
    Some(
        by_power
            .into_iter()
            .map(|(k, rests)| (k, Atom::add_many(rests.iter())))
            .filter(|(_, c)| !c.is_zero())
            .collect(),
    )
}

/// The explicit integer power of ε of one factor of a term (the counting of
/// [`drop_explicit_eps_above`]).
enum ExplicitEps {
    /// `ε` or `ε^n` with an integer n
    Power(i64),
    /// `ε^x` with x not an integer (the reference route refuses it)
    NotInteger,
    /// not a power of ε
    None,
}

fn explicit_eps_power(factor: &Atom, eps: Symbol) -> ExplicitEps {
    match factor.as_view() {
        AtomView::Var(v) if v.get_symbol() == eps => ExplicitEps::Power(1),
        AtomView::Pow(p) if matches!(p.get_base(), AtomView::Var(v) if v.get_symbol() == eps) => {
            match i64::try_from(p.get_exp()) {
                Ok(n) => ExplicitEps::Power(n),
                Err(_) => ExplicitEps::NotInteger,
            }
        }
        _ => ExplicitEps::None,
    }
}

fn sum_terms(value: &Atom) -> Vec<Atom> {
    match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect(),
        _ if value.is_zero() => Vec::new(),
        _ => vec![value.clone()],
    }
}

fn product_factors(term: &Atom) -> Vec<Atom> {
    match term.as_view() {
        AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect(),
        _ => vec![term.clone()],
    }
}

/// The product of two series by ε order, every order above `cutoff` left out
/// (never formed); each order's coefficient expanded once.
fn multiply_orders_truncated(
    a: &std::collections::BTreeMap<i64, Atom>,
    b: &std::collections::BTreeMap<i64, Atom>,
    cutoff: i64,
) -> std::collections::BTreeMap<i64, Atom> {
    let mut by_power = std::collections::BTreeMap::<i64, Vec<Atom>>::new();
    for (&i, x) in a {
        for (&j, y) in b {
            if i + j > cutoff {
                // b's powers ascend
                break;
            }
            by_power.entry(i + j).or_default().push((x * y).expand());
        }
    }
    by_power
        .into_iter()
        .map(|(k, products)| (k, Atom::add_many(products.iter())))
        .filter(|(_, c)| !c.is_zero())
        .collect()
}

/// [`restore_static_scalars_expanded`] with `truncate_at = Some(top)`, without
/// the whole product: the value (scalars opaque) is expanded and its terms are
/// grouped by their monomial in the scalars and their explicit power r of ε; per
/// monomial the scalars' series are multiplied order by order, each partial product
/// cut at the highest order a term of the group can still need (top − min r; the
/// series have no ε but explicit nonnegative integer powers), and each group's
/// coefficient of ε^r is multiplied by the product's orders through top − r only.
/// A term's explicit power of ε is the sum of its factors' powers, so exactly the
/// terms the reference route keeps are formed (with the same coefficients: every
/// contribution to such a term is formed), and the sum, normalized, then cut by the
/// same [`drop_explicit_eps_above`], is the same atom. `None` (the caller takes the
/// reference route) for a value of another shape: a scalar inside a function, a
/// denominator or a non-integer power, a non-integer power of ε, a series that is
/// not a polynomial in ε with ε-free coefficients, or a negative series power.
fn restore_static_scalars_truncated(value: &Atom, symbols: &[Symbol], top: i64) -> Result<Option<Atom>> {
    use std::collections::{BTreeMap, HashMap};
    type Orders = BTreeMap<i64, Atom>;
    let eps = GS.dim_epsilon;
    let mut series = HashMap::<Symbol, Orders>::with_capacity(symbols.len());
    for &symbol in symbols {
        let data = static_scalar_data(symbol)?;
        let Some(orders) = scalar_series_orders(&data.series) else {
            return Ok(None);
        };
        if orders.keys().next().is_some_and(|&low| low < 0) {
            return Ok(None);
        }
        series.insert(symbol, orders);
    }
    // the value's terms by (scalar monomial, explicit power of ε): the ε-free
    // and scalar-free rest of each term
    let expanded = value.expand();
    let mut groups = BTreeMap::<Vec<(Symbol, u32)>, BTreeMap<i64, Vec<Atom>>>::new();
    for term in sum_terms(&expanded) {
        let mut power = 0_i64;
        let mut monomial = BTreeMap::<Symbol, u32>::new();
        let mut rest = Vec::new();
        for factor in product_factors(&term) {
            match explicit_eps_power(&factor, eps) {
                ExplicitEps::Power(n) => {
                    power += n;
                    continue;
                }
                ExplicitEps::NotInteger => return Ok(None),
                ExplicitEps::None => {}
            }
            let scalar = match factor.as_view() {
                AtomView::Var(v) if series.contains_key(&v.get_symbol()) => Some((v.get_symbol(), 1_u32)),
                AtomView::Pow(p) => match (p.get_base(), i64::try_from(p.get_exp())) {
                    (AtomView::Var(v), Ok(n)) if series.contains_key(&v.get_symbol()) => {
                        match u32::try_from(n) {
                            Ok(n) if n > 0 => Some((v.get_symbol(), n)),
                            _ => return Ok(None),
                        }
                    }
                    _ => None,
                },
                _ => None,
            };
            match scalar {
                Some((symbol, n)) => *monomial.entry(symbol).or_default() += n,
                None if symbols.iter().any(|&s| factor.contains_symbol(s)) => return Ok(None),
                None if sum_power(&factor) && !factor.contains_symbol(eps) => return Ok(None),
                None => rest.push(factor),
            }
        }
        groups
            .entry(monomial.into_iter().collect())
            .or_default()
            .entry(power)
            .or_default()
            .push(Atom::mul_many(rest.iter()));
    }
    // per monomial: the product of its series through top − (lowest r of the group)
    let mut pieces = Vec::new();
    for (monomial, by_power) in groups {
        let Some(&lowest) = by_power.keys().next() else { continue };
        let cutoff = top - lowest;
        let factors = monomial
            .iter()
            .flat_map(|(symbol, n)| std::iter::repeat_n(&series[symbol], *n as usize))
            .collect::<Vec<_>>();
        // the lowest power the factors after the i-th can add (all >= 0)
        let mut after = vec![0_i64; factors.len() + 1];
        for i in (0..factors.len()).rev() {
            after[i] = after[i + 1] + factors[i].keys().next().copied().unwrap_or(0);
        }
        let mut product: Orders = BTreeMap::from([(0, Atom::num(1))]);
        for (i, factor) in factors.iter().enumerate() {
            product = multiply_orders_truncated(&product, factor, cutoff - after[i + 1]);
            if product.is_empty() {
                break;
            }
        }
        for (r, rests) in by_power {
            let coefficient = Atom::add_many(rests.iter());
            for (&k, order) in product.range(..=top - r) {
                let eps_power = Atom::var(eps).pow(Atom::num(r + k));
                pieces.push((eps_power * &coefficient * order).expand());
            }
        }
    }
    let out = Atom::add_many(pieces.iter());
    if out.is_zero() {
        return Ok(Some(out));
    }
    drop_explicit_eps_above(&out, top).map(Some)
}

/// The terms of an expanded value whose explicit integer power of ε is at most
/// `top` (factors with ε inside a non-integer exponent, e.g. (p²)^(−ε), are
/// left alone: such a term contributes only at orders >= its explicit power, so
/// dropping the terms above `top` keeps every order <= top exactly). For a
/// polynomial in ε this is the series truncation at `top`.
fn drop_explicit_eps_above(value: &Atom, top: i64) -> Result<Atom> {
    let eps = GS.dim_epsilon;
    let terms = match value.as_view() {
        AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
        _ => vec![value.clone()],
    };
    let mut kept = Vec::with_capacity(terms.len());
    for term in terms {
        let mut power = 0i64;
        let factors = match term.as_view() {
            AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
            _ => vec![term.clone()],
        };
        for factor in factors {
            match factor.as_view() {
                AtomView::Var(v) if v.get_symbol() == eps => power += 1,
                AtomView::Pow(p) if matches!(p.get_base(), AtomView::Var(v) if v.get_symbol() == eps) => {
                    power += i64::try_from(p.get_exp()).map_err(|_| eyre!("a non-integer power of ε in a restored value"))?;
                }
                _ => {}
            }
        }
        if power <= top {
            kept.push(term);
        }
    }
    Ok(Atom::add_many(kept.iter()))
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

/// A Laurent series in ε on its coefficient list (lane-qrow, the row
/// algebra of [`PropagatorInsertionEvaluator::record_row_body`]): `c[i]`
/// is the ε-free coefficient of `ε^(low + i)`, and the series is EXACT
/// through `ε^top` (`top` may exceed the last stored power: the missing
/// coefficients are exact zeros, e.g. for a pole part). Products,
/// inverses and truncations are arithmetic on the lists: each coefficient is
/// a sum of products of the inputs' coefficients, expanded once; nothing
/// is re-expanded as a whole series, and nothing beyond the exact range is
/// ever produced (an operation that would need more is a hard error).
#[derive(Clone, Debug)]
struct EpsSeries {
    low: i64,
    top: i64,
    c: Vec<Atom>,
}

impl EpsSeries {
    /// An exact zero (exact at every order).
    fn zero() -> Self {
        Self { low: 0, top: i64::MAX / 4, c: Vec::new() }
    }

    /// The coefficient of ε^k (zero outside the stored range; `k` must be
    /// inside the exact range).
    fn at(&self, k: i64) -> Atom {
        debug_assert!(k <= self.top, "coefficient ε^{k} beyond the exact order ε^{}", self.top);
        if k < self.low || k >= self.low + self.c.len() as i64 {
            Atom::Zero
        } else {
            self.c[(k - self.low) as usize].clone()
        }
    }

    /// The lowest power with a nonzero coefficient (`None` for zero).
    fn valuation(&self) -> Option<i64> {
        self.c.iter().position(|x| !x.is_zero()).map(|i| self.low + i as i64)
    }

    /// `value` expanded in ε through ε^top by ONE series call; every
    /// coefficient ε-free (an ε left inside a coefficient is a hard error).
    fn of(value: &Atom, top: i64) -> Result<Self> {
        if value.is_zero() {
            return Ok(Self::zero());
        }
        let expanded = value.series(GS.dim_epsilon, 0, top)?.to_atom().expand();
        Self::of_polynomial(&expanded, top)
    }

    /// A Laurent polynomial in ε (expanded; integer powers, ε-free
    /// coefficients), exact through `top`; powers above `top` are dropped.
    fn of_polynomial(expanded: &Atom, top: i64) -> Result<Self> {
        let summands = match expanded.as_view() {
            AtomView::Add(sum) => sum.iter().map(|t| t.to_owned()).collect::<Vec<_>>(),
            _ if expanded.is_zero() => Vec::new(),
            _ => vec![expanded.clone()],
        };
        let mut by_power = std::collections::BTreeMap::<i64, Vec<Atom>>::new();
        for summand in summands {
            let factors = match summand.as_view() {
                AtomView::Mul(m) => m.iter().map(|f| f.to_owned()).collect::<Vec<_>>(),
                _ => vec![summand.clone()],
            };
            let mut power = 0_i64;
            let mut rest = Vec::with_capacity(factors.len());
            for factor in factors {
                match factor.as_view() {
                    AtomView::Var(v) if v.get_symbol() == GS.dim_epsilon => power += 1,
                    AtomView::Pow(p) if matches!(p.get_base_exp().0, AtomView::Var(v) if v.get_symbol() == GS.dim_epsilon) => {
                        power += i64::try_from(p.get_base_exp().1)
                            .map_err(|_| eyre!("a non-integer power of ε in {summand}"))?;
                    }
                    _ => {
                        ensure!(!factor.contains_symbol(GS.dim_epsilon), "ε inside a coefficient factor {factor} of {summand}");
                        rest.push(factor);
                    }
                }
            }
            if power <= top {
                by_power.entry(power).or_default().push(Atom::mul_many(rest.iter()));
            }
        }
        let Some((&low, _)) = by_power.iter().next() else {
            return Ok(Self { low: 0, top, c: Vec::new() });
        };
        let high = *by_power.keys().last().unwrap();
        let mut c = vec![Atom::Zero; (high - low + 1) as usize];
        for (k, terms) in by_power {
            c[(k - low) as usize] = Atom::add_many(terms.iter());
        }
        Ok(Self { low, top, c })
    }

    /// The same series known through `top` only (`top` <= its exact order).
    fn truncated(&self, top: i64) -> Result<Self> {
        ensure!(top <= self.top, "row algebra: ε^{top} asked of a series exact through ε^{}", self.top);
        let keep = (top - self.low + 1).clamp(0, self.c.len() as i64) as usize;
        Ok(Self { low: self.low, top, c: self.c[..keep].to_vec() })
    }

    /// The pole part (negative powers), exact at every order.
    fn pole(&self) -> Self {
        let keep = (-self.low).clamp(0, self.c.len() as i64) as usize;
        Self { low: self.low, top: i64::MAX / 4, c: self.c[..keep].to_vec() }
    }

    fn combine(&self, other: &Self, sign: i64) -> Self {
        if self.c.is_empty() && other.c.is_empty() {
            return Self { low: 0, top: self.top.min(other.top), c: Vec::new() };
        }
        let top = self.top.min(other.top);
        let low = match (self.c.is_empty(), other.c.is_empty()) {
            (true, _) => other.low,
            (_, true) => self.low,
            _ => self.low.min(other.low),
        };
        let high = (self.low + self.c.len() as i64).max(other.low + other.c.len() as i64).min(top + 1);
        let c = (low..high.max(low))
            .map(|k| {
                let (a, b) = (self.at_unchecked(k), other.at_unchecked(k));
                if sign > 0 { (&a + &b).expand() } else { (&a - &b).expand() }
            })
            .collect();
        Self { low, top, c }
    }

    fn at_unchecked(&self, k: i64) -> Atom {
        if k < self.low || k >= self.low + self.c.len() as i64 { Atom::Zero } else { self.c[(k - self.low) as usize].clone() }
    }

    fn add(&self, other: &Self) -> Self {
        self.combine(other, 1)
    }

    fn sub(&self, other: &Self) -> Self {
        self.combine(other, -1)
    }

    /// `factor` (ε-free) times the series.
    fn scaled(&self, factor: &Atom) -> Self {
        Self { low: self.low, top: self.top, c: self.c.iter().map(|x| (factor * x).expand()).collect() }
    }

    /// The product, exact through min(top, its exact order
    /// min(top_a + v_b, top_b + v_a)); coefficients only up to the last
    /// power the two stored lists can reach.
    fn mul(&self, other: &Self, top: i64) -> Self {
        let (va, vb) = (self.valuation(), other.valuation());
        let (Some(va), Some(vb)) = (va, vb) else {
            // a zero factor: the product is zero as far as that factor is known
            let exact = match (va, vb) {
                (None, Some(vb)) => self.top.saturating_add(vb),
                (Some(va), None) => other.top.saturating_add(va),
                _ => self.top.min(other.top),
            };
            return Self { low: 0, top: top.min(exact), c: Vec::new() };
        };
        let exact = self.top.saturating_add(vb).min(other.top.saturating_add(va));
        let top = top.min(exact);
        let low = va + vb;
        let high = top.min(self.low + self.c.len() as i64 - 1 + other.low + other.c.len() as i64 - 1);
        let c = (low..=high)
            .map(|k| {
                let terms = (va..=(k - vb))
                    .filter_map(|i| {
                        let (a, b) = (self.at_unchecked(i), other.at_unchecked(k - i));
                        (!a.is_zero() && !b.is_zero()).then(|| a * b)
                    })
                    .collect::<Vec<_>>();
                Atom::add_many(terms.iter()).expand()
            })
            .collect();
        Self { low, top, c }
    }

    /// The exact constant 1.
    fn one() -> Self {
        Self { low: 0, top: i64::MAX / 4, c: vec![Atom::num(1)] }
    }

    /// 1/self through ε^top: the leading coefficient must be a nonzero
    /// MONOMIAL (a number times integer powers of symbols: the unit bubble's
    /// 1/ε coefficient, e.g. 𝑖/(16 𝜋²)), so its inverse is a monomial and
    /// every coefficient of the inverse a polynomial in the others' coefficients.
    fn inverse(&self, top: i64) -> Result<Self> {
        let v = self.valuation().ok_or_else(|| eyre!("row algebra: the inverse of a zero series"))?;
        let lead = self.at(v);
        let factor_ok = |f: AtomView<'_>| match f {
            AtomView::Num(_) | AtomView::Var(_) => true,
            AtomView::Pow(p) => matches!(p.get_base_exp(), (AtomView::Var(_), AtomView::Num(_))),
            _ => false,
        };
        let monomial = match lead.as_view() {
            AtomView::Mul(m) => m.iter().all(factor_ok),
            other => factor_ok(other),
        };
        ensure!(
            monomial && !lead.is_zero(),
            "row algebra: the leading coefficient {lead} of the series to invert is not a nonzero monomial"
        );
        // self = ε^v (a_0 + a_1 ε + ...), 1/self = ε^(-v) (b_0 + b_1 ε + ...),
        // b_0 = 1/a_0, b_n = −(Σ_{i=1..n} a_i b_{n−i}) / a_0; exact through
        // ε^(top_self − 2v) at most
        let top = top.min(self.top - 2 * v);
        let inv_lead = (Atom::num(1) / &lead).expand();
        let n_max = (top + v).max(-1);
        let mut b: Vec<Atom> = Vec::with_capacity((n_max + 1).max(0) as usize);
        for n in 0..=n_max {
            if n == 0 {
                b.push(inv_lead.clone());
                continue;
            }
            let terms = (1..=n)
                .filter_map(|i| {
                    let a = self.at_unchecked(v + i);
                    (!a.is_zero()).then(|| a * &b[(n - i) as usize])
                })
                .collect::<Vec<_>>();
            b.push((-(&inv_lead) * Atom::add_many(terms.iter())).expand());
        }
        Ok(Self { low: -v, top, c: b })
    }

    /// Σ c_i ε^(low+i), expanded (the form the row stores).
    fn to_atom(&self) -> Atom {
        let eps = Atom::var(GS.dim_epsilon);
        Atom::add_many(
            self.c
                .iter()
                .enumerate()
                .filter(|(_, x)| !x.is_zero())
                .map(|(i, x)| x * eps.pow(Atom::num(self.low + i as i64)))
                .collect::<Vec<_>>()
                .iter(),
        )
        .expand()
    }

    /// Whether every negative power has a zero coefficient.
    fn is_pole_free(&self) -> bool {
        self.c.iter().enumerate().all(|(i, x)| self.low + i as i64 >= 0 || x.expand().is_zero())
    }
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
    /// The row (closed form factors of the attached-necklace coefficients) of a
    /// standalone two-point graph at parent depth `depth`, every term a vakint
    /// record ([`Self::record_row`]): the dressed row's route with no holes
    /// ([`Self::skeleton_two_point_row`]), so its records carry the same
    /// skeleton provenance as the counterterm of the same graph (the
    /// ORIGINAL graph's closed cycles as `original_cycles`; without it a
    /// record inside a decorated quotient counted the decorated graph's
    /// cycles: Q_L4_2146, lane-rows2 refusal B). `projection` decides how a
    /// gluon row is closed ([`GluonRowProjection`]); ghost and quark rows
    /// ignore it.
    pub fn two_point_row(
        &self,
        graph: &FeynmanDiagram,
        vakint: &Vakint,
        depth: usize,
        projection: GluonRowProjection,
    ) -> Result<TwoPointRow> {
        self.skeleton_two_point_row(graph, &[], vakint, depth, projection)
            .wrap_err_with(|| format!("two-point row of {}", graph.name()))
    }

    /// The projected counterterm of a native dressed skeleton whose holes
    /// carry the given two-point rows: ONE graph, the skeleton with every
    /// hole a tagged vertex carrying its complete row, through ONE R*
    /// evaluation (lane-onegraph DESIGN §1). Nothing inside a vertex is a
    /// subgraph of the forest. `depth` is the skeleton's order (skeleton loops
    /// plus hole orders): each `e_j` of an order-`N` hole is truncated at
    /// `eps^(depth - N + j - 1)`. The caller supplies the root projection and
    /// applies the skeleton's weight, colour and nf. A failure is an error
    /// naming the skeleton.
    pub fn skeleton_counterterm(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        closing: bool,
        project: impl FnMut(&Graph, &Model, &RStarPlan) -> Result<Atom>,
    ) -> Result<Atom> {
        ensure_conventional(
            &self.settings,
            "PropagatorInsertionEvaluator::skeleton_counterterm",
        )?;
        ensure!(
            skeleton.cuts().is_empty(),
            "skeleton evaluation requires an uncut amplitude"
        );
        self.onegraph_counterterm(skeleton, holes, vakint, depth, closing, project)
            .wrap_err_with(|| format!("one-graph skeleton route of {}", skeleton.name()))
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
        // the skeleton's counterterm: a pole-only output (see the truncation below)
        self.onegraph_skeleton_tagged(skeleton, holes, vakint, depth, true)
    }

    /// [`Self::onegraph_skeleton`] (the graph, the relabelings, the chains).
    pub(super) fn onegraph_skeleton_tagged(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        pole_only: bool,
    ) -> Result<Option<(FeynmanDiagram, Vec<DiagramRelabeling>, Vec<(usize, usize)>)>> {
        ensure_conventional(
            &self.settings,
            "PropagatorInsertionEvaluator::onegraph_skeleton",
        )?;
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
        // review 16 finding 2 (lane-taylor's verifier, condition (b)): a hole
        // row that reads zero through its depth is a BOUNDED zero (its tail is
        // unknown), never an exact one: refused here, not dropped
        if let Some(hole) = holes.iter().zip(&rows).find(|(_, row)| row.is_zero()).map(|(hole, _)| hole) {
            bail!(
                "hole_row_bounded_zero: the {:?} hole row at vertex {:?} ({} loop(s)) reads zero through ε^{} (depth {depth}); a bounded zero is not an exact zero (review 16 finding 2)",
                hole.row.field,
                hole.vertex,
                hole.row.loops(),
                depth as i64 - hole.row.loops() as i64 - 1
            );
        }
        // The unit bubble (GammaLoop's normalisation, the one every row was
        // built with) at the same depth; its pole K(B).
        // an immediate scalar constant also under a capture request (F20); a vakint direct record since lane-rows
        let unit = crate::uv::rstar::sink::immediate_row("unit_scalar_bubble", || {
            self.unit_scalar_bubble(vakint, depth)
        })?;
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
            // a metric gluon row (one form factor a) is read as a (q² g − q q):
            // form factors [a, −a] (lane-qrow), as a transverse two-form row
            let forms = (0..row.field.form_factors())
                .map(|k| {
                    let e = (0..row.coefficients.len())
                        .map(|j| row.tensor_form_factor(j, k))
                        .collect::<Vec<_>>();
                    let collected = collect_powers(&row_polynomial(&e, &y, &kb)?.expand(), placeholder)?;
                    // The coefficient c_m of x^m is kept only through the grade the
                    // output can need (lane-rows2; owner: "truncating in epsilon to the
                    // order that is needed for the computation, especially when there
                    // are multiple insertions"). N = the hole's order, L = the parent's
                    // order (`order`), depth = the entry's truncation (L + extra).
                    //  - Grading. e_j of the hole is exact through ε^(depth−N+j−1) and
                    //    y = B x − K(B) starts at ε^(−1) (the K(B) unit-bubble
                    //    subtraction is INSIDE y, so it is counted here), hence every c_m
                    //    is exact through ε^(depth−N−1) and never below ε^(−N): this is
                    //    the hole's certificate in the capture (sink.rs
                    //    record_certificate: truncated(v, depth−N+j−1), j = 0 here).
                    //  - Counterterm (pole_only): the output is the pole part of the
                    //    entry at depth = L (more orders with a truncation extra t:
                    //    through ε^(t−1)). Every R* term multiplies the hole factor by
                    //    integrals and UV/IR counterterms over a partition of the other
                    //    L − N loops, at most one pole per loop (nested R* poles and the
                    //    IR soft multipliers included: they live on those loops), so an
                    //    error at grade G in c_m reaches grade >= G − (L − N); it is
                    //    harmless for G >= depth − N. With several holes the joint budget
                    //    Σ_h G_h <= depth − Σ_h N_h − 1 projected on one hole (the others
                    //    at their lowest grade −N_h') gives the same per-hole bound
                    //    depth − N_h; the pair cut itself is vakint's truncation of the
                    //    insertion product. Kept: through ε^(depth−N), ONE grade of
                    //    margin above what the certificate states exact (depth−N−1); the
                    //    static rule min_i(d_i − (L − ℓ_i)) sees the same d_i as before.
                    //  - Row (not pole_only): an error at grade G reaches an output e_k
                    //    at grade >= G − (L − N) − (L − k) (the d_j -> e_j recursion
                    //    multiplies by K(B) once per step); the output needs grade
                    //    depth − L + k − 1, so G >= depth + L − N is harmless; kept
                    //    through ε^(depth + L − N) (one grade of margin). Without a cut
                    //    the unit-bubble powers carried c_m to ε^16 at depth 7 and
                    //    vakint's direct reader declined the record (Q L3 107).
                    let top = if pole_only {
                        depth as i64 - row.loops() as i64
                    } else {
                        depth as i64 + order as i64 - row.loops() as i64
                    };
                    collected
                        .into_iter()
                        .map(|(m, c)| Ok((m, truncate(&c, top)?)))
                        .filter(|r| !matches!(r, Ok((_, c)) if c.is_zero()))
                        .collect::<Result<Vec<_>>>()
                })
                .collect::<Result<Vec<_>>>()?;
            // THE OWNER'S FORM (2026-11-27, verbatim: "The epsilon series should
            // indeed not be expanded during contraction: it is static. Make sure
            // that the whole amplitude R(sigma) is inserted in the form (C_A/ep
            // +nf/ep +..)*tensor structure"): the vertex is Σ_m S_m x^m × T(q),
            // S_m = ε^(−p) C one static scalar per (hole, marker power m) — an
            // opaque symbol with its ε-series, pole order p and exact-through
            // order as data ([`static_scalar`]), substituted only after the
            // record's value returns ([`restore_static_scalars`]) — and T the
            // exact, ε-free tensor structure: q² g^{μν} − q^μ q^ν for a gluon row
            // whose form factors are opposite term by term (transverse), slash(q)
            // for a quark, q² for a ghost. A gluon row that is not transverse
            // (the T+L validation switch) gets one scalar per structure (q² g and
            // q q). The hole's certified order (capture certificate): depth − N − 1.
            let exact_through = depth as i64 - row.loops() as i64 - 1;
            // one static scalar per (hole, marker power, colour/n_f monomial):
            // the hole's colour and n_f stay explicit beside the scalar (the
            // owner's "(C_A/ep + nf/ep + ..)"; the sink's bucket split reads
            // them, as before the static form), each scalar a pure ε-series
            let scalar = |list: &[(u32, Atom)]| -> Result<Atom> {
                let mut terms = Vec::with_capacity(list.len());
                for (m, c) in list {
                    for (monomial, part) in colour_monomials(c) {
                        let s = monomial * static_scalar(&part, exact_through)?;
                        terms.push(if *m == 0 { s } else { s * x.pow(Atom::num(*m as i64)) });
                    }
                }
                Ok(Atom::add_many(terms.iter()))
            };
            let transverse = row.field == HoleField::Gluon
                && forms[0].len() == forms[1].len()
                && forms[0].iter().zip(&forms[1]).all(|((m, a), (n, b))| m == n && (a + b).expand().is_zero());
            let tensor = if transverse {
                scalar(&forms[0])? * hole_tensor(&current, vertex, row.field, &[Atom::num(1), Atom::num(-1)])?
            } else {
                let width = row.field.form_factors();
                let mut out = Atom::Zero;
                for (k, list) in forms.iter().enumerate() {
                    let unit = (0..width).map(|i| Atom::num(i64::from(i == k))).collect::<Vec<_>>();
                    out = out + scalar(list)? * hole_tensor(&current, vertex, row.field, &unit)?;
                }
                out
            };
            // review 16 finding 2, condition (b): a hole whose every coefficient
            // reads zero after the truncation is a bounded zero: refused, never
            // a zero vertex (a coefficient that reads zero beside nonzero ones is
            // dropped: one q-degree per field, condition (c))
            if tensor.is_zero() {
                bail!(
                    "hole_bounded_zero: every coefficient of the {:?} hole at vertex {vertex:?} ({} loop(s)) reads zero through its kept order (review 16 finding 2)",
                    row.field,
                    row.loops()
                );
            }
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
        if !holes.is_empty() && (crate::uv::rstar::plan::uv_children_log() || insertion_identity_log()) {
            eprintln!(
                "SKELETON_ONEGRAPH graph={} holes={} orders={:?} depth={depth}",
                skeleton.name(),
                holes.len(),
                holes.iter().map(|h| h.row.loops()).collect::<Vec<_>>()
            );
        }
        // Terminal sink (H11): the one term of this skeleton; each tagged
        // vertex with j = 0 (its coefficients mix every e_j: the lowest
        // validity, e_0's, applies)
        crate::uv::rstar::sink::begin_necklace(
            0,
            &chains
                .iter()
                .zip(holes)
                .map(|(&(vertex, _), hole)| (vertex, hole.row.loops(), 0))
                .collect::<Vec<_>>(),
        );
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
        Ok(tagged)
    }

    /// The renormalized two-point function of a dressed two-point skeleton
    /// `T` (two external legs of one quantum field) whose holes carry the
    /// given rows, as the closed form factors of its attached-necklace
    /// coefficients: the one-graph skeleton through ONE renormalized
    /// two-point evaluation, split by line-weight power before integration
    /// (lane-onegraph DESIGN §9). The result has order
    /// `N = loops(T) + sum_h N_h` and is truncated at `eps^(depth - N + k - 1)`
    /// for `e_k`. A gluon row is closed as `projection` says
    /// ([`GluonRowProjection`]: one form factor from the metric trace, or two).
    /// A failure is an error naming the skeleton.
    pub fn skeleton_two_point_row(
        &self,
        skeleton: &FeynmanDiagram,
        holes: &[SkeletonHole<'_>],
        vakint: &Vakint,
        depth: usize,
        projection: GluonRowProjection,
    ) -> Result<TwoPointRow> {
        ensure_conventional(
            &self.settings,
            "PropagatorInsertionEvaluator::skeleton_two_point_row",
        )?;
        let order = skeleton.loop_count() + holes.iter().map(|h| h.row.loops()).sum::<usize>();
        ensure!(
            order <= depth,
            "two-point skeleton order {order} exceeds the requested depth {depth}"
        );
        let field = external_field(skeleton)?;
        self.onegraph_two_point_row(skeleton, holes, vakint, depth, order, field, projection)
            .wrap_err_with(|| format!("one-graph two-point row of {}", skeleton.name()))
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
        projection: GluonRowProjection,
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
            return Ok(TwoPointRow::zero_projected(field, projection, order, depth));
        }
        let Some((term, _, chains)) =
            self.onegraph_skeleton_tagged(skeleton, holes, vakint, depth, false)?
        else {
            return Ok(TwoPointRow::zero_projected(field, projection, order, depth));
        };
        // the records of the row's terms see each tagged vertex as the
        // counterterm route does (skeleton scope, K5 provenance: a vertex
        // whose coefficients carry ε poles is an `ins:` insertion)
        let provenance =
            crate::uv::rstar::uncontracted::k5::skeleton_provenance(skeleton, &term, &chains)?;
        crate::uv::rstar::expression::in_dressed_scope(|| {
            crate::uv::rstar::expression::in_skeleton_scope(|| {
                crate::uv::rstar::uncontracted::k5::in_skeleton_context(provenance, || {
                    self.record_row(&term, vakint, depth, order, field, projection)
                })
            })
        })
    }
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

impl PropagatorInsertionEvaluator {
    /// lane-rows: the row (closed form factors of the attached-necklace
    /// coefficients `e_j`) of the two-point graph `graph` of order `order`
    /// (its loops plus its tagged vertices' orders), every term a vakint
    /// DIRECT record with the field's projector ATTACHED (the physics choice
    /// of R*; nothing is projected or contracted on the GammaLoop side):
    /// ghost `1`; quark `Tr[p̸ X]` (the row slot on the outgoing quark leg);
    /// gluon under [`GluonRowProjection::Metric`] (the default) the metric
    /// `g_{μν}` alone, ONE form factor; under [`GluonRowProjection::Both`]
    /// (validation) both, `g_{μν}` and `p_μ p_ν / p²` (homogeneous of
    /// degree 0). The renormalisation algebra of
    /// `renormalized_insertion_core` (δ, d_j, the attached e_j) is linear in
    /// the open tensor and acts per projected channel; the form factors follow
    /// as scalars:
    /// ghost `A = s/p²`; quark `A = s/(Tr[1] p²)`; gluon (metric) `a = s1/((d−1)p²)`
    /// (per graph `a + (a+b)/(d−1)`: only the level's sum is transverse); gluon
    /// (both) `a = (s1 − s2/p²)/((d−1)p²)`, `b = (d s2/p² − s1)/((d−1)p²)`. The
    /// d-dependent normalisation is applied per term, INSIDE K (owners' rule).
    /// `e_j` truncated at `ε^(depth − order + j − 1)`.
    pub(super) fn record_row(
        &self,
        graph: &FeynmanDiagram,
        vakint: &Vakint,
        depth: usize,
        order: usize,
        field: HoleField,
        projection: GluonRowProjection,
    ) -> Result<TwoPointRow> {
        // R8 (F20): a row entry under a capture request runs immediately with the
        // request suspended, is never captured, and is refused only if a capture
        // is pushed inside it
        super::super::sink::immediate_row("two_point_row", || {
            self.record_row_body(graph, vakint, depth, order, field, projection)
        })
    }

    fn record_row_body(
        &self,
        graph: &FeynmanDiagram,
        vakint: &Vakint,
        depth: usize,
        order: usize,
        field: HoleField,
        projection: GluonRowProjection,
    ) -> Result<TwoPointRow> {
        let gl = graph.to_gamma_loop_graph(None, true)?;
        let boundary = gl.external_filter::<SuBitGraph>();
        let (external_edge, _) = RStarIntegrand::physical_external_routing(&gl, &boundary)?;
        let external = usize::from(external_edge);
        let shape = super::super::propagator::insertion_shape(&gl)?
            .map_err(|reason| eyre!("two-point graph {} has no closed form: {reason}", graph.name()))?;
        // (projector, power of p²) per channel
        use super::super::propagator::InsertionShape;
        // R*'s own root closures (the projectors vakint takes on root records)
        use super::super::expression::RootClosure;
        let support = gl.no_dummy().subtract(&boundary);
        let closure = |kind: RootClosure| {
            RStarIntegrand::root_closure_of(&gl, &support, kind, external_edge)
        };
        let channels: Vec<(Atom, i64)> = match (field, &shape) {
            // lane-qrow: the metric trace alone by default (the level's sum is
            // transverse); the longitudinal closure only under the validation switch
            (HoleField::Gluon, InsertionShape::Gluon { .. }) => match projection {
                GluonRowProjection::Metric => vec![(closure(RootClosure::Metric)?, 0)],
                GluonRowProjection::Both => vec![
                    (closure(RootClosure::Metric)?, 0),
                    (closure(RootClosure::Longitudinal)?, -1),
                ],
            },
            (HoleField::Ghost, InsertionShape::Scalar) => vec![(closure(RootClosure::Scalar)?, 0)],
            (HoleField::Quark, InsertionShape::Quark { row, .. }) => {
                quark_row_slot_on_outgoing_leg(graph, row)?;
                vec![(closure(RootClosure::DiracSlash)?, 0)]
            }
            (field, shape) => {
                return Err(eyre!(
                    "two-point graph {} of field {field:?} has shape {}",
                    graph.name(),
                    shape.kind()
                ));
            }
        };
        let started = Instant::now();
        let mut plan = RStarPlan::with_automatic_edge(&gl, graph.model(), &self.settings)?;
        if let Some(cache) = &self.counterterm_cache {
            plan = plan.with_counterterm_cache(cache.clone());
        }
        let continued = |value: &Atom| -> Result<Atom> {
            Ok(crate::uv::approx::integrated::Integrated::regulated_for_expansion(
                value,
                "renormalized_sigma",
            )?
            .into_owned())
        };
        let bubble_integral = self
            .unit_bubble(vakint, depth)?
            .replace(function!(GS.emr_mom, 0, W_.x___))
            .with(function!(GS.emr_mom, external, W_.x___));
        let bubble_integral = continued(&bubble_integral)?;
        let binomial = |n: usize, k: usize| -> i64 {
            (0..k).fold(1i64, |acc, i| acc * (n - i) as i64 / (i + 1) as i64)
        };
        // Every term of every channel from vakint (scalars), continued in d.
        let mut channel_terms = Vec::with_capacity(channels.len());
        // sweep on: the channels whose terms vakint left as campaign packages
        // (every channel's packages are written in one pass; one typed
        // outcome naming every package, vakint's error its source)
        let mut waiting = crate::uv::settings::PSweepWaiting::default();
        for (projector, p2_power) in &channels {
            let Some(groups) = waiting.note(plan.physical_row_terms(
                &gl,
                graph.model(),
                vakint,
                &self.settings,
                depth,
                projector,
                *p2_power,
            ))?
            else {
                continue;
            };
            channel_terms.push(
                groups
                    .into_iter()
                    .map(|(n, value)| Ok((n, continued(&value)?)))
                    .collect::<Result<std::collections::BTreeMap<_, _>>>()?,
            );
        }
        waiting.finish(())?;
        // Each term on the form factors of the open tensor BEFORE the
        // renormalisation algebra: K (and δ = −K[total]) acts on the form
        // factors of X = a p² g + b p p (gluon), X = A p² (ghost), X = A p̸
        // (quark), as on the open tensor; the projections carry d (g^μ_μ = d)
        // and K[d·T] ≠ d·K[T], so the algebra may not act on the projections.
        // gluon: s1 = g·X, s2/p² = (p p/p²)·X: a = (s1 − s2/p²)/((d−1)p²),
        // b = (d s2/p² − s1)/((d−1)p²); metric only: a = s1/((d−1)p²) (the
        // normalisation inside K, before δ); ghost A = s/p²; quark A = s/(Tr[1] p²).
        let d = Atom::num(4) - Atom::num(2) * Atom::var(GS.dim_epsilon);
        let index_free = Minkowski {}.new_rep(GS.dim).to_symbolic([]);
        let p = function!(GS.emr_mom, external, &index_free);
        let pp = function!(SPENSO_TAG.dot, &p, &p);
        let keys = channel_terms
            .iter()
            .flat_map(|terms| terms.keys().copied())
            .collect::<BTreeSet<usize>>();
        let term = |c: usize, n: usize| channel_terms[c].get(&n).cloned().unwrap_or(Atom::Zero);
        let mut basis = vec![std::collections::BTreeMap::new(); field.row_width(projection)];
        for &n in &keys {
            let values = match &shape {
                InsertionShape::Gluon { .. } => match projection {
                    GluonRowProjection::Metric => vec![term(0, n) / ((&d - 1) * &pp)],
                    GluonRowProjection::Both => {
                        let (s1, s2_over_p2) = (term(0, n), term(1, n));
                        vec![
                            (&s1 - &s2_over_p2) / ((&d - 1) * &pp),
                            (&d * &s2_over_p2 - &s1) / ((&d - 1) * &pp),
                        ]
                    }
                },
                InsertionShape::Scalar => vec![term(0, n) / &pp],
                InsertionShape::Quark { trace_of_one, .. } => {
                    let trace = trace_of_one.replace(Atom::var(GS.dim)).with(d.clone());
                    vec![term(0, n) / (trace * &pp)]
                }
            };
            for (f, value) in values.into_iter().enumerate() {
                basis[f].insert(n, continued(&value.expand())?);
            }
        }
        // lane-qrow (orchestrator 2026-11-28): the renormalisation algebra on
        // COEFFICIENT LISTS ([`EpsSeries`]). Every input is expanded in ε once
        // (the values through ε^t0, the unit bubble as deep as 1/B^n needs);
        // 1/B, the powers 1/B^n and kb^m, the binomial combination d_j, the
        // attached coefficients e_j and their truncations are list arithmetic,
        // each coefficient expanded once. The same exact coefficients as the
        // symbolic series of the whole expressions (e_j is kept through
        // ε^(t0 + j), t0 = depth − order − 1), so the stored rows are the same
        // bytes; no `together` on whole series.
        let t0 = depth as i64 - order as i64 - 1;
        let mut series_basis = Vec::with_capacity(basis.len());
        let mut lowest = i64::MAX;
        for groups in &basis {
            let mut series = std::collections::BTreeMap::new();
            for (&n, value) in groups {
                ensure!(n <= order, "a row term scales as X^(-{n} eps) beyond the order {order}");
                let s = EpsSeries::of(value, t0)?;
                if n >= 1
                    && let Some(v) = s.valuation()
                {
                    lowest = lowest.min(v);
                }
                series.insert(n, s);
            }
            series_basis.push(series);
        }
        // 1/B through ε^(t0 + 1 − lowest) gives 1/B^n through ε^(t0 + n − lowest)
        // (1/B starts at ε^1), so value × 1/B^n is exact through ε^(t0 + n)
        let bubble_valuation = EpsSeries::of(&bubble_integral, 0)?
            .valuation()
            .ok_or_else(|| eyre!("two-point row of {}: the unit bubble is zero", graph.name()))?;
        let inverse_top = if lowest == i64::MAX { 1 } else { t0 + 1 - lowest };
        let bubble = EpsSeries::of(&bubble_integral, (inverse_top + 2 * bubble_valuation).max(-1))?;
        let kb = bubble.pole();
        let inverse = bubble.inverse(inverse_top)?;
        let mut inverse_powers = vec![EpsSeries::one()];
        for n in 1..=order {
            let next = inverse_powers[n - 1].mul(&inverse, t0 + n as i64 - lowest.min(t0 + n as i64));
            inverse_powers.push(next);
        }
        let mut kb_powers = vec![EpsSeries::one()];
        for m in 1..=order {
            let next = kb_powers[m - 1].mul(&kb, i64::MAX / 4);
            kb_powers.push(next);
        }
        let scale_free = |s: &EpsSeries| s.c.iter().all(|x| !x.contains_symbol(Symbol::LOG) && !x.contains_symbol(GS.mu_r_sq));
        let mut form_factors = Vec::with_capacity(series_basis.len());
        for groups in &series_basis {
            // δ = −K[total]: the pole part of the sum of every term
            let mut total_pole = EpsSeries::zero();
            for s in groups.values() {
                total_pole = total_pole.add(&s.pole());
            }
            let mut normalized = vec![EpsSeries::zero(); order + 1];
            for (&n, s) in groups {
                let term = s.mul(&inverse_powers[n], t0 + n as i64);
                ensure!(term.top >= t0 + n as i64, "two-point row of {}: X^(-{n} eps) term exact through ε^{} only, ε^{} needed", graph.name(), term.top, t0 + n as i64);
                normalized[n] = normalized[n].add(&term);
            }
            normalized[0] = normalized[0].sub(&total_pole);
            let mut dj_all = Vec::with_capacity(order + 1);
            for j in 0..=order {
                let top = t0 + j as i64;
                let mut dj = EpsSeries::zero();
                for k in j..=order {
                    let term = kb_powers[k - j].mul(&normalized[k], top).scaled(&Atom::num(binomial(k, j)));
                    ensure!(term.top >= top, "two-point row of {}: d_{j} term exact through ε^{} only, ε^{top} needed", graph.name(), term.top);
                    dj = dj.add(&term);
                }
                let dj = dj.truncated(top)?;
                ensure!(
                    dj.is_pole_free(),
                    "summed two-point coefficient d_{j} of {} has epsilon poles: {}",
                    graph.name(),
                    dj.to_atom()
                );
                ensure!(scale_free(&dj), "summed two-point coefficient d_{j} of {} retains a scale: {}", graph.name(), dj.to_atom());
                dj_all.push(dj);
            }
            // the attached basis: Σ_j e_j [y^j + δ(e_j) y^(j-1)] = Σ_j d_j y^j
            let mut e = vec![EpsSeries::zero(); order + 1];
            e[order] = dj_all[order].clone();
            for j in (0..order).rev() {
                let top = t0 + j as i64;
                let next = &e[j + 1];
                let next_bubble = next.mul(&bubble, -1);
                ensure!(next_bubble.top >= -1, "two-point row of {}: the pole of e_{} B exact through ε^{} only", graph.name(), j + 1, next_bubble.top);
                let correction = next.mul(&kb, top).sub(&next_bubble.pole());
                ensure!(correction.top >= top, "two-point row of {}: e_{j} correction exact through ε^{} only", graph.name(), correction.top);
                let ej = dj_all[j].sub(&correction).truncated(top)?;
                ensure!(ej.is_pole_free(), "attached necklace coefficient e_{j} of {} has epsilon poles", graph.name());
                e[j] = ej;
            }
            form_factors.push(e);
        }
        tracing::info!(
            uv = true,
            rstar = true,
            timing = true,
            order = order,
            depth = depth,
            channels = channels.len(),
            projection = projection.as_str(),
            seconds = started.elapsed().as_secs_f64(),
            "Computed a two-point row from vakint records"
        );
        let p2_symbol = symbol!("gammalooprs::skeleton_projection_p2");
        let scalar = |value: &Atom| -> Result<Atom> {
            // dot(p, p) -> p2, dim -> 4 - 2 eps; the momentum must be gone.
            let value = value
                .replace(function!(
                    SPENSO_TAG.dot,
                    function!(GS.emr_mom, external, W_.x___),
                    function!(GS.emr_mom, external, W_.y___)
                ))
                .with(Atom::var(p2_symbol))
                .replace(Atom::var(GS.dim))
                .with(d.clone())
                .expand();
            ensure!(
                !value.contains_symbol(GS.emr_mom) && !value.contains_symbol(p2_symbol),
                "two-point row of {} retains its momentum: {value}",
                graph.name()
            );
            Ok(value)
        };
        let mut row = TwoPointRow::zero_projected(field, projection, order, depth);
        for j in 0..=order {
            let top = depth as i64 - order as i64 + j as i64 - 1;
            // coefficient by coefficient (lane-qrow: the lists of [`EpsSeries`]):
            // dot(p, p) -> p2 inside each ε-free coefficient, which must stay
            // ε-free (no scalar D left in a coefficient), then Σ c_i ε^i
            row.coefficients[j] = form_factors
                .iter()
                .map(|e| -> Result<Atom> {
                    let series = e[j].truncated(top)?;
                    let eps = Atom::var(GS.dim_epsilon);
                    let mut terms = Vec::with_capacity(series.c.len());
                    for (i, c) in series.c.iter().enumerate() {
                        if c.is_zero() {
                            continue;
                        }
                        let c = scalar(c)?;
                        ensure!(
                            !c.contains_symbol(GS.dim_epsilon),
                            "two-point row of {}: a coefficient of e_{j} carries the scalar dimension: {c}",
                            graph.name()
                        );
                        terms.push(c * eps.pow(Atom::num(series.low + i as i64)));
                    }
                    Ok(Atom::add_many(terms.iter()).expand())
                })
                .collect::<Result<Vec<_>>>()?;
        }
        // the depth is stated and the certified range checked by the constructor (review 12 finding 10)
        Ok(TwoPointRow::new(field, depth, row.coefficients)?.with_origin(graph.name().to_string()))
    }
}

/// Convention of `hole_tensor`: the quark row index sits on the outgoing
/// quark line; checked on the graph's boundary before the p-slash projector
/// is attached there.
fn quark_row_slot_on_outgoing_leg(graph: &FeynmanDiagram, row: &Atom) -> Result<()> {
    let mut found = None;
    row.visitor(&mut |view| {
        if let AtomView::Fun(f) = view
            && f.get_symbol() == feynkit_graph::symbols::hedge_index()
            && let Ok(h) = i64::try_from(f.get(0))
        {
            found = Some(h as usize);
        }
        found.is_none()
    });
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
        found.is_some_and(|h| outgoing.contains(&h)),
        "quark two-point graph {}: the gamma row slot {row} is not on the outgoing leg ({outgoing:?})",
        graph.name()
    );
    Ok(())
}


#[cfg(test)]
mod row_depth_tests {
    //! Review 12 finding 10 (astra-impl-9): a two-point row carries its depth
    //! as data; a parent that needs more orders than the row has is refused
    //! with the row's identity and both depths; the depth is content.
    use super::*;

    /// lane-rows2, the owner's form: a hole coefficient splits into colour /
    /// n_f monomials (the `beta::` symbols) times parts free of them; the parts
    /// sum back to the coefficient.
    #[test]
    fn colour_monomials_split_and_sum_back() {
        let e = eps();
        let ca = Atom::var(symbolica::symbol!("beta::cA"));
        let nf = Atom::var(symbolica::symbol!("beta::nf"));
        let i2r = Atom::var(symbolica::symbol!("beta::I2R"));
        let gs = Atom::var(symbolica::symbol!("UFO::gs"));
        let c = (&gs * &gs) * (&ca * Atom::num(5) / &e - &ca * &e + &i2r * &nf * Atom::num(4) / &e + Atom::num(7));
        let parts = colour_monomials(&c);
        assert_eq!(parts.len(), 3);
        for (monomial, part) in &parts {
            assert!(!part.contains_symbol(ca.get_symbol().unwrap()) && !part.contains_symbol(nf.get_symbol().unwrap()), "{monomial}: {part}");
        }
        let back = Atom::add_many(parts.iter().map(|(m, p)| m * p).collect::<Vec<_>>().iter());
        assert!((back - &c).expand().is_zero());
    }

    /// Review 16 finding 2: a zero coefficient never becomes a static scalar
    /// (a bounded zero is refused, not turned into an exact 0).
    #[test]
    fn a_zero_coefficient_is_not_a_static_scalar() {
        assert!(static_scalar(&Atom::Zero, 3).is_err());
    }

    fn eps() -> Atom {
        Atom::var(GS.dim_epsilon)
    }

    /// A one-loop ghost row at depth `d`: e_0 = 0, e_1 = 1 + ε + … + ε^(d-1)
    /// (e_1 known through ε^(d-1-1+1-1) = ε^(d-1)).
    fn ghost_row(depth: usize) -> TwoPointRow {
        let e1 = Atom::add_many((0..depth).map(|k| eps().pow(Atom::num(k as i64))).collect::<Vec<_>>().iter());
        TwoPointRow::new(HoleField::Ghost, depth, vec![vec![Atom::Zero], vec![e1]]).unwrap()
    }

    /// The reviewer's probe: a depth-4 row passed to a parent of depth 7 was
    /// truncated "again" (a no-op) and consumed as if it were depth 7.
    #[test]
    fn a_shallow_row_is_refused_by_a_deeper_parent_naming_both_depths() {
        let row = ghost_row(4).with_origin("row 17 sha 0123abcd");
        let error = row.truncated(7).unwrap_err().to_string();
        assert!(error.contains("row 17 sha 0123abcd"), "{error}");
        assert!(error.contains("depth 4"), "{error}");
        assert!(error.contains("depth 7"), "{error}");
        assert!(error.contains("refused"), "{error}");
    }

    /// A row whose known prefix is zero must not read as an exact zero at a
    /// deeper parent (the one-graph skeleton returns zero for a zero row).
    #[test]
    fn a_zero_prefix_row_is_refused_not_a_literal_zero() {
        let row = TwoPointRow::zero(HoleField::Quark, 2, 4).with_origin("q L2 zero prefix");
        assert!(row.is_zero());
        assert!(row.truncated(6).is_err());
        assert!(row.truncated(4).unwrap().is_zero());
    }

    #[test]
    fn a_deep_row_serves_a_shallower_parent_with_its_label_lowered() {
        let deep = ghost_row(7);
        let shallow = deep.truncated(4).unwrap();
        assert_eq!(shallow.depth(), 4);
        assert_eq!(shallow, ghost_row(4));
        assert_eq!(deep.truncated(7).unwrap(), deep);
    }

    /// The depth is part of the content: the same coefficients at two depths
    /// are two rows (digest and equality); the identity is not content.
    #[test]
    fn depth_is_content_and_origin_is_not() {
        let coefficients = vec![vec![Atom::Zero], vec![Atom::num(1)]];
        let at4 = TwoPointRow::new(HoleField::Ghost, 4, coefficients.clone()).unwrap();
        let at7 = TwoPointRow::new(HoleField::Ghost, 7, coefficients).unwrap();
        assert_eq!(at4.coefficients_json(), at7.coefficients_json());
        assert_ne!(at4.content_sha256(), at7.content_sha256());
        assert_ne!(at4, at7);
        assert_eq!(at4.content_sha256(), twopoint_row_sha256(4, &at4.coefficients_json()));
        assert_eq!(at4.clone().with_origin("x").content_sha256(), at4.content_sha256());
        assert_eq!(at4.clone().with_origin("x"), at4);
    }

    /// lane-qrow, the row algebra on coefficient lists: every operation
    /// record_row_body uses gives the coefficients of the symbolic series of
    /// the whole expression, exactly (expanded atoms compared), for a
    /// bubble-like series (a 1/ε pole and symbolic higher orders) and a
    /// value with a double pole, a rational factor 1/(3 − 2ε) and symbols.
    #[test]
    fn eps_series_lists_reproduce_the_symbolic_series() {
        let e = eps();
        let (x, y) = (Atom::var(symbol!("rowalg_x")), Atom::var(symbol!("rowalg_y")));
        let bubble = (Atom::num(1) / &e + Atom::num(2) + Atom::num(3) * &e + &x * e.pow(Atom::num(2)) + Atom::num(7) * e.pow(Atom::num(5))).expand();
        let value = ((&x + &y * &e + Atom::num(5) / e.pow(Atom::num(2)) - &x * &y * e.pow(Atom::num(3))) / (Atom::num(3) - Atom::num(2) * &e)).expand();
        let symbolic = |a: &Atom, top: i64| a.series(GS.dim_epsilon, 0, top).unwrap().to_atom().expand();
        for t0 in [-1_i64, 0, 2, 4] {
            let s = EpsSeries::of(&value, t0).unwrap();
            assert_eq!(s.to_atom(), symbolic(&value, t0), "value through ε^{t0}");
            let lowest = s.valuation().unwrap();
            let inverse_top = t0 + 1 - lowest;
            let b = EpsSeries::of(&bubble, inverse_top - 2).unwrap();
            let inverse = b.inverse(inverse_top).unwrap();
            let mut power = EpsSeries::one();
            for n in 0..=3_i64 {
                if n > 0 {
                    power = power.mul(&inverse, t0 + n - lowest);
                }
                let product = s.mul(&power, t0 + n);
                assert!(product.top >= t0 + n, "n {n}: exact through {} only", product.top);
                let expected = symbolic(&(&value / bubble.pow(Atom::num(n))), t0 + n);
                assert_eq!(product.truncated(t0 + n).unwrap().to_atom(), expected, "value / B^{n} through ε^{}", t0 + n);
            }
            // kb^m × series, pole parts, a difference, a scale
            let kb = b.pole();
            assert_eq!(kb.to_atom(), symbolic(&bubble, -1));
            let kb2 = kb.mul(&kb, i64::MAX / 4);
            // kb^2 starts at ε^-2: the value is needed two orders deeper (as normalized[k] in record_row_body)
            let p = kb2.mul(&EpsSeries::of(&value, t0 + 2).unwrap(), t0).scaled(&Atom::num(3));
            assert!(kb2.mul(&s, t0).top == t0 - 2, "a too shallow factor limits the exact order");
            let expected = symbolic(&(Atom::num(3) * symbolic(&bubble, -1).pow(Atom::num(2)) * &value), t0);
            assert_eq!(p.truncated(t0).unwrap().to_atom(), expected);
            // a double-pole value: both factors deep enough for the pole part (record_row_body
            // multiplies a pole-free e_(j+1), so B through ε^-1 suffices there)
            let (deep, deep_b) = (EpsSeries::of(&value, 1).unwrap(), EpsSeries::of(&bubble, 2).unwrap());
            assert!(deep.mul(&deep_b, -1).top >= -1 && deep.mul(&b.truncated(-1).unwrap(), -1).top < -1);
            let pole_of_product = deep.mul(&deep_b, -1).pole();
            assert_eq!(pole_of_product.to_atom(), symbolic(&(&value * &bubble), -1));
            let difference = s.sub(&s.pole()).truncated(t0).unwrap();
            assert!(difference.is_pole_free());
            assert_eq!(difference.to_atom(), (symbolic(&value, t0) - symbolic(&value, -1)).expand());
        }
        // an inverse needs a nonzero monomial leading coefficient (𝑖/(16 𝜋²) x: fine,
        // x + y: refused); a zero series is refused
        let i_pi = Atom::i() / (Atom::num(16) * Atom::var(Symbol::PI).pow(Atom::num(2)));
        let mono = (&i_pi * &x / &e + &y).expand();
        let inv = EpsSeries::of(&mono, 3).unwrap().inverse(3).unwrap();
        assert_eq!(inv.to_atom(), symbolic(&(Atom::num(1) / &mono), 3));
        assert!(EpsSeries::of(&((&x + &y) / &e), 3).unwrap().inverse(2).is_err());
        assert!(EpsSeries::zero().inverse(2).is_err());
    }

    /// Review 14 finding 6 (the reviewer's probe): a shallow series against its
    /// deeper completion, e_1 = ε vs ε + ε^7, both labelled depth 7 for a one-loop
    /// ghost row (known through ε^6): an ε-dependent factor 1/ε would make them
    /// differ inside depth 7 under the same label, so both operations refuse it;
    /// ε-free factors act on both identically.
    #[test]
    fn depth_preserving_operations_take_eps_free_factors_only() {
        let row = |e1: Atom| TwoPointRow::new(HoleField::Ghost, 7, vec![vec![Atom::Zero], vec![e1]]);
        let shallow = row(eps()).unwrap();
        // its completion ε + ε^7 is outside the declared range at depth 7 (the constructor refuses it) ...
        assert!(row(eps() + eps().pow(Atom::num(7))).is_err());
        // ... and agrees with the shallow row on every order the label certifies
        let completion_at_8 = TwoPointRow::new(HoleField::Ghost, 8, vec![vec![Atom::Zero], vec![eps() + eps().pow(Atom::num(7))]]).unwrap();
        assert_eq!(completion_at_8.truncated(7).unwrap(), shallow);
        // review 16 finding 4: the pole in BOTH spellings, 1/ε and −2/(D−4), refused
        // by both operations (a map: a substitution of the symbol x carried by the rows)
        let x = Atom::var(symbol!("rowmap_x"));
        let with_x = |depth: usize, e1: Atom| TwoPointRow::new(HoleField::Ghost, depth, vec![vec![Atom::Zero], vec![(&x * e1).expand()]]).unwrap();
        let (shallow_x, completion_x) = (with_x(7, eps()), with_x(8, eps() + eps().pow(Atom::num(7))));
        let d_pole = Atom::num(-2) / (Atom::var(GS.dim) - Atom::num(4));
        for pole in [Atom::num(1) / eps(), d_pole.clone()] {
            let rule = [Replacement::new(x.to_pattern(), pole.clone())];
            for row in [&shallow_x, &completion_x] {
                let error = row.map_coefficients(&rule).unwrap_err().to_string();
                assert!(error.contains("ε-free after D → 4 − 2ε") && error.contains("a pole"), "{error}");
            }
            let mut sum = TwoPointRow::zero(HoleField::Ghost, 1, 7);
            let error = sum.add_scaled(&shallow, &pole).unwrap_err().to_string();
            assert!(error.contains("ε-dependent weight") && error.contains("a pole"), "{error}");
            let mut sum = TwoPointRow::zero(HoleField::Ghost, 1, 8);
            assert!(sum.add_scaled(&completion_at_8, &pole).is_err());
        }
        // ε-free factors (a weight, a substitution; D-free after continuation too): allowed,
        // and they commute with truncation
        let three = [Replacement::new(x.to_pattern(), Atom::num(3))];
        assert_eq!(completion_x.map_coefficients(&three).unwrap().truncated(7).unwrap(), shallow_x.map_coefficients(&three).unwrap());
        assert_eq!(shallow_x.map_coefficients(&three).unwrap().coefficients()[1][0], (Atom::num(3) * eps()).expand());
        let mut sum = TwoPointRow::zero(HoleField::Ghost, 1, 7);
        sum.add_scaled(&shallow, &Atom::num(2)).unwrap();
        assert_eq!(sum.coefficients()[1][0], (Atom::num(2) * eps()).expand());
        let d_one = (Atom::var(GS.dim) - Atom::num(2)) / (Atom::var(GS.dim) - Atom::num(2));
        sum.add_scaled(&shallow, &d_one).unwrap();
        assert_eq!(sum.coefficients()[1][0], (Atom::num(3) * eps()).expand());
        // the constructor: e_1 = −2/(D−4) is a pole (refused like 1/ε); e_1 = (4−D)/2 is ε
        // (stored as ε), and its depth-8 completion spelled in D truncates to the same row
        let error = row(d_pole).unwrap_err().to_string();
        assert!(error.contains("not a polynomial in ε") && error.contains("a pole"), "{error}");
        let eps_in_d = (Atom::num(4) - Atom::var(GS.dim)) / Atom::num(2);
        assert_eq!(row(eps_in_d.clone()).unwrap(), shallow);
        let completion_in_d = TwoPointRow::new(HoleField::Ghost, 8, vec![vec![Atom::Zero], vec![&eps_in_d + eps_in_d.pow(Atom::num(7))]]).unwrap();
        assert_eq!(completion_in_d, completion_at_8);
        assert_eq!(completion_in_d.truncated(7).unwrap(), shallow);
    }

    #[test]
    fn rows_of_different_depths_do_not_add() {
        let mut sum = TwoPointRow::zero(HoleField::Ghost, 1, 7);
        sum.add_scaled(&ghost_row(7), &Atom::num(2)).unwrap();
        let error = sum.add_scaled(&ghost_row(4).with_origin("member 3"), &Atom::num(1)).unwrap_err().to_string();
        assert!(error.contains("member 3") && error.contains("depth 4") && error.contains("depth 7"), "{error}");
    }

    /// The constructor states the depth and checks the certified range: no
    /// pole, nothing beyond ε^(D-N+j-1), the field's width, depth >= order.
    #[test]
    fn the_constructor_checks_the_certified_range() {
        // e_1 of a 1-loop row at depth 4 is known through ε^3
        let e1_beyond = Atom::num(1) + eps().pow(Atom::num(4));
        assert!(TwoPointRow::new(HoleField::Ghost, 4, vec![vec![Atom::Zero], vec![e1_beyond.clone()]]).is_err());
        assert!(TwoPointRow::new(HoleField::Ghost, 5, vec![vec![Atom::Zero], vec![e1_beyond]]).is_ok());
        let pole = Atom::num(1) + eps().pow(Atom::num(-1));
        assert!(TwoPointRow::new(HoleField::Ghost, 7, vec![vec![Atom::Zero], vec![pole]]).is_err());
        // a gluon row has two form factors or (metric only) one, the same at every order
        assert!(TwoPointRow::new(HoleField::Gluon, 7, vec![vec![Atom::Zero], vec![Atom::Zero]]).is_ok());
        assert!(TwoPointRow::new(HoleField::Gluon, 7, vec![vec![Atom::Zero; 2], vec![Atom::Zero; 2]]).is_ok());
        assert!(TwoPointRow::new(HoleField::Gluon, 7, vec![vec![Atom::Zero; 3], vec![Atom::Zero; 3]]).is_err());
        assert!(TwoPointRow::new(HoleField::Gluon, 7, vec![vec![Atom::Zero; 2], vec![Atom::Zero]]).is_err());
        assert!(TwoPointRow::new(HoleField::Ghost, 7, vec![vec![Atom::Zero; 2], vec![Atom::Zero; 2]]).is_err());
        assert!(TwoPointRow::new(HoleField::Ghost, 2, vec![vec![Atom::Zero]; 4]).is_err());
    }

    /// lane-qrow: a metric-only gluon row (one form factor a per order) has the
    /// width of its projection, is read by a tagged vertex as [a, −a] =
    /// a (q² g − q q), and does not mix with a two-form-factor row in a sum.
    #[test]
    fn a_metric_gluon_row_has_one_form_factor_and_reads_as_the_transverse_tensor() {
        let a1 = Atom::num(3) + Atom::num(2) * eps();
        let metric = TwoPointRow::new(HoleField::Gluon, 7, vec![vec![Atom::Zero], vec![a1.clone()]]).unwrap();
        assert!(metric.is_metric());
        assert_eq!(metric.width(), 1);
        assert_eq!(metric.tensor_form_factor(1, 0), a1);
        assert_eq!(metric.tensor_form_factor(1, 1), (-&a1).expand());
        let both = TwoPointRow::new(HoleField::Gluon, 7, vec![vec![Atom::Zero; 2], vec![a1.clone(), (-&a1).expand()]]).unwrap();
        assert!(!both.is_metric());
        for k in 0..2 {
            assert_eq!(metric.tensor_form_factor(1, k), both.tensor_form_factor(1, k), "form factor {k}");
        }
        assert_eq!(TwoPointRow::zero_projected(HoleField::Gluon, GluonRowProjection::Metric, 1, 7).width(), 1);
        assert_eq!(TwoPointRow::zero_projected(HoleField::Gluon, GluonRowProjection::Both, 1, 7).width(), 2);
        assert_eq!(TwoPointRow::zero_projected(HoleField::Ghost, GluonRowProjection::Both, 1, 7).width(), 1);
        assert_eq!(metric.zero_like().width(), 1);
        let mut sum = metric.zero_like();
        sum.add_scaled(&metric, &Atom::num(2)).unwrap();
        assert_eq!(sum.coefficients()[1][0], (Atom::num(2) * &a1).expand());
        let error = both.zero_like().add_scaled(&metric, &Atom::num(1)).unwrap_err().to_string();
        assert!(error.contains("do not mix"), "{error}");
        assert_eq!(metric.truncated(5).unwrap().width(), 1);
    }
}

#[cfg(test)]
mod restore_static_scalars_tests {
    //! lane-wf2: the truncated restore (the hole series multiplied order by order,
    //! cut at the record's order) is the reference route's atom (substitute,
    //! expand the whole product, drop the orders above the cut) BYTE FOR BYTE:
    //! `Atom == Atom` compares the raw bytes; the canonical text (the stored row
    //! coefficients and evaluation digests) and the display text are compared too.
    use super::*;

    fn eps() -> Atom {
        Atom::var(GS.dim_epsilon)
    }

    /// A small deterministic generator (no dependency, reproducible failures).
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0 >> 33
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }

        /// A rational with a numerator up to ±10^6 and a denominator up to 9973.
        fn rational(&mut self) -> Atom {
            let numerator = self.below(2_000_001) as i64 - 1_000_000;
            let denominator = 1 + self.below(9973) as i64;
            Atom::num(numerator) / Atom::num(denominator)
        }
    }

    /// The colour / flavour monomials and constants of a row coefficient.
    fn colour(i: u64) -> Atom {
        let ca = Atom::var(symbol!("beta::cA"));
        let zeta3 = Atom::var(symbol!("restore_test::zeta3"));
        match i % 8 {
            0 => Atom::num(1),
            1 => ca,
            2 => Atom::var(symbol!("beta::cF")),
            3 => Atom::var(symbol!("beta::nf")) * Atom::var(symbol!("beta::TF")),
            4 => ca.pow(Atom::num(2)),
            5 => zeta3,
            6 => ca * zeta3,
            _ => Atom::var(symbol!("beta::nf")) * Atom::var(symbol!("beta::TF")) * Atom::var(symbol!("beta::cF")),
        }
    }

    /// Σ_{k=low}^{high} ε^k Σ q κ (1 to `width` terms per order).
    fn laurent(rng: &mut Lcg, low: i64, high: i64, width: u64) -> Atom {
        let mut terms = Vec::new();
        for k in low..=high {
            for _ in 0..1 + rng.below(width) {
                terms.push(rng.rational() * colour(rng.below(8)) * eps().pow(Atom::num(k)));
            }
        }
        Atom::add_many(terms.iter()).expand()
    }

    /// A registered static scalar `ε^(−p) C` of a nonzero coefficient with a pole
    /// of order `pole` and `orders` further orders.
    fn scalar(rng: &mut Lcg, pole: i64, orders: i64, width: u64) -> Atom {
        loop {
            let c = laurent(rng, -pole, orders - pole, width);
            if !c.is_zero() {
                return static_scalar(&c, orders - pole).unwrap();
            }
        }
    }

    /// The reference route and the truncated route at `top`, compared byte for
    /// byte; asserts the truncated route was taken (not its fallback).
    fn assert_same(value: &Atom, top: i64, context: &str) -> (f64, f64) {
        let symbols = static_scalars_in(value);
        assert!(!symbols.is_empty(), "{context}: no static scalar");
        let started = std::time::Instant::now();
        let reference = restore_static_scalars_expanded(value, &symbols, Some(top)).unwrap();
        let reference_s = started.elapsed().as_secs_f64();
        let started = std::time::Instant::now();
        let truncated = restore_static_scalars_truncated(value, &symbols, top)
            .unwrap()
            .unwrap_or_else(|| panic!("{context}: the truncated route fell back"));
        let truncated_s = started.elapsed().as_secs_f64();
        assert!(truncated == reference, "{context} top {top}: bytes differ\n{truncated}\n{reference}");
        assert_eq!(truncated.to_canonical_string(), reference.to_canonical_string(), "{context} top {top}");
        assert_eq!(truncated.to_string(), reference.to_string(), "{context} top {top}");
        assert!(restore_static_scalars(value, Some(top)).unwrap() == reference, "{context} top {top}: public entry");
        (reference_s, truncated_s)
    }

    /// The explicit ε powers of the untruncated restored value (lowest, highest).
    fn power_range(value: &Atom) -> (i64, i64) {
        let full = restore_static_scalars(value, None).unwrap();
        let powers = sum_terms(&full)
            .iter()
            .map(|t| {
                product_factors(t)
                    .iter()
                    .map(|f| match explicit_eps_power(f, GS.dim_epsilon) {
                        ExplicitEps::Power(n) => n,
                        _ => 0,
                    })
                    .sum::<i64>()
            })
            .collect::<Vec<_>>();
        (*powers.iter().min().unwrap(), *powers.iter().max().unwrap())
    }

    /// Random records with 1 to 4 holes (scalars drawn from a small pool, so a
    /// scalar repeats: C², C⁴), several scalar monomials per record, a base series
    /// with poles, opaque ε-dependent factors (X^(−ε), 1/(3 − 2ε)) on some terms,
    /// expanded and unexpanded values; every cut from below the lowest order
    /// (a zero result) to above the highest (nothing dropped).
    #[test]
    fn the_truncated_restore_is_the_expanded_restore_byte_for_byte() {
        let mut rng = Lcg(0x5eed_2026_1201);
        let scale = Atom::var(symbol!("restore_test::X")).pow(-eps());
        let rational = Atom::num(1) / (Atom::num(3) - Atom::num(2) * eps());
        for case in 0..24 {
            let pool = (0..3).map(|_| {
                let pole = rng.below(3) as i64;
                let orders = 2 + rng.below(3) as i64;
                scalar(&mut rng, pole, orders, 2)
            }).collect::<Vec<_>>();
            let holes = 1 + (case % 4) as usize;
            let mut parts = Vec::new();
            for _ in 0..1 + rng.below(3) {
                let mut part = laurent(&mut rng, -2, 2, 2);
                match rng.below(4) {
                    0 => part = part * &scale,
                    1 => part = part * &rational,
                    _ => {}
                }
                for _ in 0..holes {
                    part = part * &pool[rng.below(pool.len() as u64) as usize];
                }
                parts.push(part);
            }
            let value = Atom::add_many(parts.iter());
            let value = if case % 3 == 0 { value } else { value.expand() };
            let (low, high) = power_range(&value);
            for top in [low - 1, low, (low + high) / 2, high - 1, high, high + 1] {
                assert_same(&value, top, &format!("case {case} ({holes} holes)"));
            }
            // and the untruncated route is the reference route itself
            let symbols = static_scalars_in(&value);
            assert!(restore_static_scalars(&value, None).unwrap() == restore_static_scalars_expanded(&value, &symbols, None).unwrap());
        }
    }

    /// The c-5147 shape (a one-loop base, four one-loop gluon holes): the four
    /// holes carry the same row, so the record holds powers of the same scalars
    /// (one per line-weight power m), each a pole 1/ε times a series through ε^6
    /// with colour and ζ3 coefficients; the base a one-loop series through ε^4,
    /// cut at ε^(terms − loops − 1) = ε^4 (terms 6). Times printed for the record.
    #[test]
    fn a_four_hole_one_loop_record_restores_byte_for_byte() {
        let mut rng = Lcg(5147);
        let per_m = (0..3).map(|_| scalar(&mut rng, 1, 6, 3)).collect::<Vec<_>>();
        for holes in 1..=4_usize {
            let mut parts = Vec::new();
            // every way of giving the holes a line-weight power m (as multisets)
            let mut choice = vec![0_usize; holes];
            loop {
                let mut part = laurent(&mut rng, -1, 4, 2);
                for &m in &choice {
                    part = part * &per_m[m];
                }
                parts.push(part);
                let Some(i) = (0..holes).rev().find(|&i| choice[i] + 1 < per_m.len()) else { break };
                choice[i] += 1;
                for j in i + 1..holes {
                    choice[j] = choice[i];
                }
            }
            let value = Atom::add_many(parts.iter()).expand();
            let (reference_s, truncated_s) = assert_same(&value, 4, &format!("{holes} holes"));
            eprintln!("RESTORE_TEST holes={holes} monomials={} reference_s={reference_s:.3} truncated_s={truncated_s:.3}", parts.len());
        }
    }

    /// A value that cancels only after the substitution (two scalars of the same
    /// pole, one series twice the other): the reference route returns the zero of
    /// its expansion, the truncated route the zero of its sum; the same bytes at
    /// every cut, as is the all-dropped zero.
    #[test]
    fn a_value_cancelling_after_the_substitution_is_the_same_zero() {
        let c = (Atom::var(symbol!("beta::cA")) / eps() + Atom::num(3) + Atom::num(5) * eps()).expand();
        let one = static_scalar(&c, 3).unwrap();
        let two = static_scalar(&(Atom::num(2) * &c).expand(), 3).unwrap();
        assert_ne!(static_scalars_in(&one), static_scalars_in(&two));
        let base = (Atom::num(1) / eps() + Atom::num(7) + eps()).expand();
        let value = (&base * (Atom::num(2) * &one * &one - &two * &one)).expand();
        assert!(!value.is_zero());
        for top in [-3, -1, 0, 2, 9] {
            assert_same(&value, top, "cancelling");
            assert!(restore_static_scalars(&value, Some(top)).unwrap() == Atom::Zero, "top {top}");
        }
        assert!(restore_static_scalars(&value, None).unwrap() == Atom::Zero);
    }

    /// A value of another shape takes the reference route (a scalar inside a
    /// function argument, a scalar in a denominator): same result, no error.
    #[test]
    fn another_shape_falls_back_to_the_reference_route() {
        let mut rng = Lcg(7);
        let c = scalar(&mut rng, 1, 3, 2);
        let symbols = static_scalars_in(&c);
        let f = function!(symbol!("restore_test::f"), &c);
        for value in [(&c * &f).expand(), (&c * &c / (Atom::num(1) + &c)).expand()] {
            assert!(restore_static_scalars_truncated(&value, &static_scalars_in(&value), 2).unwrap().is_none(), "{value}");
            let reference = restore_static_scalars_expanded(&value, &static_scalars_in(&value), Some(2)).unwrap();
            assert!(restore_static_scalars(&value, Some(2)).unwrap() == reference);
        }
        assert_eq!(symbols.len(), 1);
    }
}

#[cfg(test)]
mod restore_static_scalars_adversarial {
    //! Verifier (lane-wf2 restore-scalars-verify): shapes the implementer's tests do not
    //! reach — series starting above ε^0 (the partial-product cut tightened by the
    //! later factors' lowest orders), sparse series (gaps), deep poles in the value,
    //! opaque ε factors, symbolic denominators, single-term values, errors, and an
    //! Add-denominator single-term series against an undistributed Add in the value.
    use super::*;

    fn eps() -> Atom {
        Atom::var(GS.dim_epsilon)
    }

    fn sym(name: &str) -> Atom {
        Atom::var(symbol!(name))
    }

    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            self.0 >> 33
        }

        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }

        fn rational(&mut self) -> Atom {
            let numerator = self.below(2001) as i64 - 1000;
            let numerator = if numerator == 0 { 1 } else { numerator };
            Atom::num(numerator) / Atom::num(1 + self.below(97) as i64)
        }
    }

    /// An ε-free coefficient: a rational times a colour / symbol shape (monomial
    /// denominators and functions included; no Add denominator).
    fn coefficient(rng: &mut Lcg) -> Atom {
        let q = rng.rational();
        match rng.below(9) {
            0 => q,
            1 => q * sym("beta::cA"),
            2 => q * sym("beta::cF") * sym("beta::nf"),
            3 => q * sym("beta::cA").pow(Atom::num(-1)),
            4 => q * function!(symbol!("adv::zeta"), Atom::num(3)),
            5 => q * sym("beta::cA").pow(Atom::num(3)),
            6 => q * sym("adv::p2").pow(Atom::num(-2)),
            7 => q * sym("adv::y") * sym("beta::TF"),
            _ => q * function!(symbol!("adv::UNKNOWN"), Atom::num(1 + rng.below(5) as i64), Atom::num(rng.below(3) as i64)),
        }
    }

    /// Σ_{k in low..=high, kept with probability 1/2} ε^k (1 or 2 coefficients);
    /// possibly zero.
    fn sparse(rng: &mut Lcg, low: i64, high: i64) -> Atom {
        let mut terms = Vec::new();
        for k in low..=high {
            if rng.below(2) == 0 {
                continue;
            }
            for _ in 0..1 + rng.below(2) {
                terms.push(coefficient(rng) * eps().pow(Atom::num(k)));
            }
        }
        Atom::add_many(terms.iter()).expand()
    }

    /// A static scalar of a coefficient of valuation in [−2, 3] (a positive valuation
    /// gives a series starting at ε^1..ε^3), sparse.
    fn random_scalar(rng: &mut Lcg) -> Atom {
        loop {
            let low = rng.below(6) as i64 - 2;
            let high = low + rng.below(4) as i64;
            let c = sparse(rng, low, high);
            if !c.is_zero() {
                return static_scalar(&c, high).unwrap();
            }
        }
    }

    /// An opaque ε-dependent factor of the value (left alone by the explicit count).
    fn opaque(rng: &mut Lcg) -> Atom {
        match rng.below(8) {
            0 => sym("adv::X").pow(-eps()),
            1 => Atom::num(1) / (Atom::num(1) - Atom::num(2) * eps()),
            2 => (Atom::num(1) + eps()).pow(Atom::num(-2)),
            3 => function!(symbol!("adv::f"), eps()),
            4 => sym("adv::X").pow(-Atom::num(2) * eps()) * function!(symbol!("adv::g"), sym("adv::y"), eps()),
            5 => Atom::num(1) / (sym("beta::cA") - Atom::num(2) * sym("beta::cF")),
            6 => sym("beta::cA") + sym("beta::nf"), // an undistributed Add (positive power)
            _ => Atom::num(1),
        }
    }

    fn reference(value: &Atom, top: Option<i64>) -> Result<Atom> {
        restore_static_scalars_expanded(value, &static_scalars_in(value), top)
    }

    fn compare(value: &Atom, top: i64, context: &str) -> bool {
        let r = reference(value, Some(top)).unwrap();
        let n = restore_static_scalars(value, Some(top)).unwrap();
        let same = n == r && n.to_canonical_string() == r.to_canonical_string();
        if !same {
            eprintln!("ADV_DIFF {context} top={top}\n  value={value}\n  new={n}\n  ref={r}");
        }
        same
    }

    fn explicit_range(value: &Atom) -> (i64, i64) {
        let full = reference(value, None).unwrap();
        let powers = sum_terms(&full)
            .iter()
            .map(|t| {
                product_factors(t)
                    .iter()
                    .map(|f| match explicit_eps_power(f, GS.dim_epsilon) {
                        ExplicitEps::Power(n) => n,
                        _ => 0,
                    })
                    .sum::<i64>()
            })
            .collect::<Vec<_>>();
        if powers.is_empty() {
            (0, 0)
        } else {
            (*powers.iter().min().unwrap(), *powers.iter().max().unwrap())
        }
    }

    /// Random records: 1–4 holes from a pool of 4 scalars (repeats), series starting
    /// at ε^0..ε^3 with gaps, value poles down to ε^-4, opaque factors, unexpanded
    /// Adds (with ε and without), scalar-free parts; EVERY cut from below the lowest
    /// order to above the highest.
    #[test]
    fn adversarial_fuzz_is_byte_identical() {
        let mut rng = Lcg(0xadd5_2026_1201);
        let (mut checked, mut failed, mut truncated_taken) = (0, 0, 0);
        let mut positive_lowest_seen = 0;
        for case in 0..80 {
            let pool = (0..4).map(|_| random_scalar(&mut rng)).collect::<Vec<_>>();
            for p in &pool {
                for s in static_scalars_in(p) {
                    if scalar_series_orders(&static_scalar_data(s).unwrap().series).unwrap().keys().next().copied().unwrap_or(0) > 0 {
                        positive_lowest_seen += 1;
                    }
                }
            }
            let holes = 1 + (case % 4) as usize;
            let mut parts = Vec::new();
            for _ in 0..1 + rng.below(3) {
                let mut part = sparse(&mut rng, -4, 2);
                if part.is_zero() {
                    part = eps().pow(Atom::num(-3)) * coefficient(&mut rng);
                }
                part = part * opaque(&mut rng);
                if rng.below(3) == 0 {
                    part = part * (Atom::num(1) + Atom::num(3) * eps()).pow(Atom::num(2));
                }
                for _ in 0..holes {
                    part = part * &pool[rng.below(pool.len() as u64) as usize];
                }
                parts.push(part);
            }
            if rng.below(3) == 0 {
                parts.push(sparse(&mut rng, -2, 3) * opaque(&mut rng));
            }
            let value = Atom::add_many(parts.iter());
            let value = if case % 2 == 0 { value } else { value.expand() };
            let symbols = static_scalars_in(&value);
            if symbols.is_empty() {
                continue;
            }
            let (low, high) = explicit_range(&value);
            for top in low - 2..=high + 2 {
                checked += 1;
                if restore_static_scalars_truncated(&value, &symbols, top).unwrap().is_some() {
                    truncated_taken += 1;
                }
                if !compare(&value, top, &format!("case {case} holes {holes}")) {
                    failed += 1;
                }
            }
        }
        eprintln!("ADV_FUZZ checked={checked} failed={failed} truncated_route={truncated_taken} positive_lowest_scalars={positive_lowest_seen}");
        assert_eq!(failed, 0);
        assert!(positive_lowest_seen > 0);
    }

    /// Fixed shapes: a bare scalar, a single term, a pure power, a negative
    /// coefficient, a bare ε, a series with a gap and a high start, poles times
    /// high orders (ε^-6 · C^3 with C = ε^2 + ε^5), a scalar-free value part.
    #[test]
    fn adversarial_fixed_shapes_are_byte_identical() {
        let e = eps();
        let ca = sym("beta::cA");
        // series ε^2 (a + b ε^3): lowest 2, gap
        let c_high = static_scalar(&(Atom::num(3) * e.pow(Atom::num(2)) + Atom::num(5) * &ca * e.pow(Atom::num(5))).expand(), 6).unwrap();
        // series with a pole: ε^-1 (1 + ε^2 cA)
        let c_pole = static_scalar(&(e.pow(Atom::num(-1)) + &ca * &e).expand(), 3).unwrap();
        let c_flat = static_scalar(&(Atom::num(7) + Atom::num(2) * &e + sym("beta::nf") * e.pow(Atom::num(2))).expand(), 2).unwrap();
        let shapes = vec![
            ("bare", c_flat.clone()),
            ("bare_high", c_high.clone()),
            ("neg", -c_high.clone()),
            ("pow3", c_high.pow(Atom::num(3))),
            ("pole6_times_high3", e.pow(Atom::num(-6)) * c_high.pow(Atom::num(3))),
            ("bare_eps", e.clone() * &c_pole * &c_high),
            ("mixed", e.pow(Atom::num(-4)) * &c_high * &c_pole * &c_flat + e.pow(Atom::num(-1)) * &c_pole + Atom::num(11) + e.pow(Atom::num(3))),
            ("only_dropped", e.pow(Atom::num(9)) * &c_high),
            ("cancel_exact", &c_high * &c_pole - &c_pole * &c_high + e.pow(Atom::num(-2)) * &c_flat),
        ];
        let mut failed = 0;
        for (name, value) in &shapes {
            if static_scalars_in(value).is_empty() {
                continue;
            }
            let (low, high) = explicit_range(value);
            for top in low - 3..=high + 3 {
                if !compare(value, top, name) {
                    failed += 1;
                }
            }
        }
        assert_eq!(failed, 0);
    }

    /// The same product registered twice: C1·C2 − C3 with c3 = c1·c2 exactly (zero
    /// at every cut), and with c3 = c1·c2 cut at ε^1 (zero through ε^1 only).
    #[test]
    fn adversarial_cancellations_are_byte_identical() {
        let mut rng = Lcg(99);
        let e = eps();
        let c1 = (e.pow(Atom::num(-1)) * coefficient(&mut rng) + coefficient(&mut rng) + e.clone() * coefficient(&mut rng) + e.pow(Atom::num(2)) * coefficient(&mut rng)).expand();
        let c2 = (e.pow(Atom::num(-2)) * coefficient(&mut rng) + e.clone() * coefficient(&mut rng) + e.pow(Atom::num(3)) * coefficient(&mut rng)).expand();
        let c12 = (&c1 * &c2).expand();
        let c12_cut = c12.series(GS.dim_epsilon, 0, 1).unwrap().to_atom().expand();
        let s1 = static_scalar(&c1, 2).unwrap();
        let s2 = static_scalar(&c2, 3).unwrap();
        let mut failed = 0;
        for (name, s3) in [("exact", static_scalar(&c12, 5).unwrap()), ("cut", static_scalar(&c12_cut, 1).unwrap())] {
            let value = (&s1 * &s2 - &s3) * (Atom::num(1) + sym("adv::X").pow(-e.clone()));
            for top in -6..=8 {
                if !compare(&value, top, name) {
                    failed += 1;
                }
            }
        }
        assert_eq!(failed, 0);
    }

    /// Errors and fallbacks: the same Ok/Err (and the same message) as the reference.
    #[test]
    fn adversarial_errors_and_fallbacks_match() {
        let e = eps();
        let c = static_scalar(&(e.pow(Atom::num(-1)) * Atom::num(2) + sym("beta::cA")).expand(), 2).unwrap();
        let half = e.pow(Atom::num(1) / Atom::num(2));
        let cases = vec![
            ("eps_half", &half * &c),
            ("eps_symbolic", e.pow(sym("adv::a")) * &c),
            ("scalar_half", c.pow(Atom::num(1) / Atom::num(2))),
            ("scalar_neg", c.pow(Atom::num(-1)) + &c),
            ("scalar_in_fun", function!(symbol!("adv::h"), &c) * &c),
            ("scalar_in_exp", sym("adv::X").pow(&c)),
        ];
        for (name, value) in cases {
            for top in [-2, 0, 2] {
                let r = reference(&value, Some(top));
                let n = restore_static_scalars(&value, Some(top));
                match (&r, &n) {
                    (Ok(r), Ok(n)) => assert!(r == n, "{name} top {top}: {r} vs {n}"),
                    (Err(r), Err(n)) => assert_eq!(format!("{r:#}"), format!("{n:#}"), "{name} top {top}"),
                    _ => panic!("{name} top {top}: reference {:?} vs new {:?}", r.as_ref().map(|a| a.to_string()), n.as_ref().map(|a| a.to_string())),
                }
                eprintln!("ADV_ERR {name} top={top} ok={}", r.is_ok());
            }
        }
    }

    /// The suspected gap: a series coefficient with an ε-free Add denominator
    /// (cA + cF)^-1 and an undistributed (cA + cF) in the value. Reported, not
    /// asserted.
    #[test]
    fn adversarial_add_denominator_report() {
        let e = eps();
        let a = sym("beta::cA") + sym("beta::cF");
        let single = static_scalar(&(Atom::num(3) / &a).expand(), 3).unwrap();
        let multi = static_scalar(&(Atom::num(3) / &a + e.clone() * sym("beta::nf")).expand(), 3).unwrap();
        for (name, value) in [
            ("single_A", &a * &single + e.pow(Atom::num(2)) * &single),
            ("single_A2_C2", a.pow(Atom::num(2)) * single.pow(Atom::num(2))),
            ("multi_A", &a * &multi),
        ] {
            for top in [0, 2] {
                let r = reference(&value, Some(top)).unwrap();
                let n = restore_static_scalars(&value, Some(top)).unwrap();
                let diff = (&r - &n).expand();
                eprintln!(
                    "ADV_ADDDEN {name} top={top} bytes_equal={} ref={r} new={n} difference_together={}",
                    r == n,
                    diff.together()
                );
            }
        }
    }

    /// Timing: the new route against the reference where nothing is truncated
    /// (top above everything) and where the cut binds, 1 and 2 holes, a value of
    /// many terms (the hot R* path must not get slower).
    #[test]
    fn adversarial_timing() {
        let mut rng = Lcg(4242);
        let e = eps();
        let mk = |rng: &mut Lcg, low: i64, high: i64| {
            let mut t = Vec::new();
            for k in low..=high {
                for _ in 0..4 {
                    t.push(coefficient(rng) * e.pow(Atom::num(k)));
                }
            }
            Atom::add_many(t.iter()).expand()
        };
        let scalars = (0..3).map(|_| static_scalar(&mk(&mut rng, -1, 6), 6).unwrap()).collect::<Vec<_>>();
        for holes in 1..=2_usize {
            let mut parts = Vec::new();
            for i in 0..12 {
                let mut part = mk(&mut rng, -3, 4) * opaque(&mut rng);
                for h in 0..holes {
                    part = part * &scalars[(i + h) % scalars.len()];
                }
                parts.push(part);
            }
            let value = Atom::add_many(parts.iter()).expand();
            let (low, high) = explicit_range(&value);
            for top in [low + 1, (low + high) / 2, high + 1] {
                let t = std::time::Instant::now();
                let r = reference(&value, Some(top)).unwrap();
                let rs = t.elapsed().as_secs_f64();
                let t = std::time::Instant::now();
                let n = restore_static_scalars(&value, Some(top)).unwrap();
                let ns = t.elapsed().as_secs_f64();
                // repeat once each (warm)
                let t = std::time::Instant::now();
                let _ = reference(&value, Some(top)).unwrap();
                let rs2 = t.elapsed().as_secs_f64();
                let t = std::time::Instant::now();
                let _ = restore_static_scalars(&value, Some(top)).unwrap();
                let ns2 = t.elapsed().as_secs_f64();
                eprintln!(
                    "ADV_TIME holes={holes} range=[{low},{high}] top={top} terms_out={} reference_s={rs:.4}/{rs2:.4} new_s={ns:.4}/{ns2:.4} same={}",
                    sum_terms(&r).len(),
                    r == n
                );
                assert!(r == n);
            }
        }
    }
}

/// A factor that is a sum or a power of a sum. Such a factor (an ε-free series
/// coefficient or value factor) can merge with the regrouped sums of the truncated
/// route and change the bytes of the result (equal in value), so both routes of
/// [`restore_static_scalars_truncated`] fall back to the expanded route on it.
fn sum_power(factor: &Atom) -> bool {
    match factor.as_view() {
        AtomView::Add(_) => true,
        AtomView::Pow(p) => matches!(p.get_base(), AtomView::Add(_)),
        _ => false,
    }
}

#[cfg(test)]
mod restore_static_scalars_adversarial2 {
    //! Verifier: the second regrouping gap — an ε-free sum denominator in the VALUE that
    //! equals a series order's coefficient sum (re-formed from separate series terms).
    use super::*;

    fn eps() -> Atom {
        Atom::var(GS.dim_epsilon)
    }

    fn sym(name: &str) -> Atom {
        Atom::var(symbol!(name))
    }

    #[test]
    fn adversarial_value_denominator_report() {
        let e = eps();
        let a = sym("beta::cA") + sym("beta::cF");
        // series: (cA + cF) ε^0 + nf ε (the ε^0 order re-forms the sum cA + cF)
        let s = static_scalar(&(&a + &e * sym("beta::nf")).expand(), 3).unwrap();
        let s2 = static_scalar(&(Atom::num(5) / &a + &e * sym("beta::nf")).expand(), 3).unwrap();
        for (name, value) in [
            ("value_den", sym("adv::x") / &a * &s + e.pow(Atom::num(3)) * &s),
            ("value_den_eps", sym("adv::x") / &a * &s * e.pow(Atom::num(-1))),
            ("series_den_two_holes", &s * &s2),
        ] {
            for top in [0, 2] {
                let r = restore_static_scalars_expanded(&value, &static_scalars_in(&value), Some(top)).unwrap();
                let n = restore_static_scalars(&value, Some(top)).unwrap();
                let fell_back = restore_static_scalars_truncated(&value, &static_scalars_in(&value), top).unwrap().is_none();
                eprintln!(
                    "ADV2 {name} top={top} bytes_equal={} canonical_equal={} fell_back={fell_back} ref={r} new={n} difference_together={}",
                    r == n,
                    r.to_canonical_string() == n.to_canonical_string(),
                    (&r - &n).expand().together()
                );
            }
        }
    }

    /// Single-threaded timing (run with --test-threads 1): 1 and 2 holes, a cut that
    /// binds and one above everything, medians of 15 runs each.
    #[test]
    fn adversarial_timing_single_thread() {
        let e = eps();
        let mut seed = 777_u64;
        let mut next = move |n: u64| {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (seed >> 33) % n
        };
        let mut coeff = |k: i64| {
            let q = Atom::num(next(2001) as i64 - 1000) / Atom::num(1 + next(97) as i64);
            let c = match next(4) {
                0 => q,
                1 => q * sym("beta::cA"),
                2 => q * sym("beta::nf") * sym("beta::TF"),
                _ => q * function!(symbol!("adv::zeta"), Atom::num(3)).pow(Atom::num(2)),
            };
            c * e.pow(Atom::num(k))
        };
        let mut series = |low: i64, high: i64, width: usize| {
            let mut t = Vec::new();
            for k in low..=high {
                for _ in 0..width {
                    t.push(coeff(k));
                }
            }
            Atom::add_many(t.iter()).expand()
        };
        let scalars = (0..3).map(|_| static_scalar(&series(-1, 6, 3), 6).unwrap()).collect::<Vec<_>>();
        let median = |mut v: Vec<f64>| {
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            v[v.len() / 2]
        };
        for holes in 1..=2_usize {
            let mut parts = Vec::new();
            for i in 0..8 {
                let mut part = series(-3, 4, 3) * sym("adv::X").pow(-e.clone());
                for h in 0..holes {
                    part = part * &scalars[(i + h) % scalars.len()];
                }
                parts.push(part);
            }
            let value = Atom::add_many(parts.iter()).expand();
            let full = restore_static_scalars(&value, None).unwrap();
            let high = sum_terms(&full)
                .iter()
                .map(|t| product_factors(t).iter().map(|f| match explicit_eps_power(f, GS.dim_epsilon) {
                    ExplicitEps::Power(n) => n,
                    _ => 0,
                }).sum::<i64>())
                .max()
                .unwrap();
            for top in [-2, 1, high + 1] {
                let (mut rs, mut ns) = (Vec::new(), Vec::new());
                for _ in 0..15 {
                    let t = std::time::Instant::now();
                    let r = restore_static_scalars_expanded(&value, &static_scalars_in(&value), Some(top)).unwrap();
                    rs.push(t.elapsed().as_secs_f64());
                    let t = std::time::Instant::now();
                    let n = restore_static_scalars(&value, Some(top)).unwrap();
                    ns.push(t.elapsed().as_secs_f64());
                    assert!(r == n);
                }
                eprintln!("ADV_TIME1 holes={holes} top={top} high={high} reference_median_s={:.5} new_median_s={:.5}", median(rs), median(ns));
            }
        }
    }
}
