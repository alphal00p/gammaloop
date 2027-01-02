//! Tensor indices carried by one half-edge, in the canonical FeynKit frame.
use std::fmt::{Display, Formatter, Result as FmtResult};

use linnet::half_edge::involution::Flow;

use super::Particle;

/// Representation family of one tensor index on a half-edge.
///
/// Spin families follow the particle's UFO `2s + 1` code; color families
/// follow its signed UFO color code, dualized on sink half-edges.
///
/// # Examples
///
/// ```
/// use feynkit_model::HalfEdgeIndexKind;
/// assert_eq!(HalfEdgeIndexKind::Fundamental.dual(), HalfEdgeIndexKind::Antifundamental);
/// assert_eq!(HalfEdgeIndexKind::Adjoint.dual(), HalfEdgeIndexKind::Adjoint);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum HalfEdgeIndexKind {
    /// Dirac bispinor index of a fermion, Spenso `bis`.
    Bispinor,
    /// Minkowski index of a boson with spin at least one, Spenso `mink`.
    Lorentz,
    /// Color-triplet index, Spenso `cof`.
    Fundamental,
    /// Color-antitriplet index, the dual of Spenso `cof`.
    Antifundamental,
    /// Color-octet index, Spenso `coad`.
    Adjoint,
    /// Color-sextet index, Spenso `cos`.
    Sextet,
    /// Color-antisextet index, the dual of Spenso `cos`.
    Antisextet,
}

impl HalfEdgeIndexKind {
    /// The color family of a signed UFO color code on a source half-edge.
    /// Singlets and unsupported codes carry no color index.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::HalfEdgeIndexKind;
    /// assert_eq!(HalfEdgeIndexKind::from_ufo_color(-3), Some(HalfEdgeIndexKind::Antifundamental));
    /// assert_eq!(HalfEdgeIndexKind::from_ufo_color(1), None);
    /// ```
    #[must_use]
    pub fn from_ufo_color(color: i64) -> Option<Self> {
        match color {
            3 => Some(Self::Fundamental),
            -3 => Some(Self::Antifundamental),
            6 => Some(Self::Sextet),
            -6 => Some(Self::Antisextet),
            8 => Some(Self::Adjoint),
            _ => None,
        }
    }

    /// The conjugate color family; spin families and the adjoint are self-dual.
    ///
    /// See [`HalfEdgeIndexKind`] for an example.
    #[must_use]
    pub fn dual(self) -> Self {
        match self {
            Self::Fundamental => Self::Antifundamental,
            Self::Antifundamental => Self::Fundamental,
            Self::Sextet => Self::Antisextet,
            Self::Antisextet => Self::Sextet,
            Self::Bispinor | Self::Lorentz | Self::Adjoint => self,
        }
    }

    /// Whether this is a spin (bispinor or Lorentz) family.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::HalfEdgeIndexKind;
    /// assert!(HalfEdgeIndexKind::Lorentz.is_spin());
    /// assert!(!HalfEdgeIndexKind::Adjoint.is_spin());
    /// ```
    #[must_use]
    pub fn is_spin(self) -> bool {
        matches!(self, Self::Bispinor | Self::Lorentz)
    }
}

impl Display for HalfEdgeIndexKind {
    fn fmt(&self, formatter: &mut Formatter<'_>) -> FmtResult {
        formatter.write_str(match self {
            Self::Bispinor => "bispinor",
            Self::Lorentz => "lorentz",
            Self::Fundamental => "fundamental",
            Self::Antifundamental => "antifundamental",
            Self::Adjoint => "adjoint",
            Self::Sextet => "sextet",
            Self::Antisextet => "antisextet",
        })
    }
}

/// One tensor index of a half-edge: its family and, when that family occurs
/// more than once on the half-edge, its one-based ordinal.
///
/// The index of half-edge `h` is GammaLoop's numerator index `hedge(h, k)`,
/// where `k` is the [local index](HalfEdgeIndexSlot::local_index). Display crates print it
/// with Spenso's representation palettes, so diagrams and tensors agree.
///
/// # Examples
///
/// ```
/// use feynkit_model::{HalfEdgeIndexKind, HalfEdgeIndexSlot};
/// let mu = HalfEdgeIndexSlot { kind: HalfEdgeIndexKind::Lorentz, ordinal: None };
/// assert_eq!(mu.local_index(), 1);
/// let second = HalfEdgeIndexSlot { ordinal: Some(2), ..mu };
/// assert_eq!(second.local_index(), 2);
/// ```
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct HalfEdgeIndexSlot {
    /// Representation family of the index.
    pub kind: HalfEdgeIndexKind,
    /// One-based position among indices of the same family; `None` when unique.
    pub ordinal: Option<usize>,
}

impl HalfEdgeIndexSlot {
    /// The second argument `k` of the index `hedge(h, k)`: the ordinal, or 1
    /// when the family is unique on its half-edge.
    ///
    /// See [`HalfEdgeIndexSlot`] for an example.
    #[must_use]
    pub fn local_index(&self) -> usize {
        self.ordinal.unwrap_or(1)
    }
}

impl Particle {
    /// The canonical tensor indices of a half-edge of this particle with the
    /// given flow: spin indices first, then color indices.
    ///
    /// Spin codes up to one (scalars and the UFO ghost code `-1`) carry none;
    /// even codes carry `spin / 2` bispinor indices and other codes `spin / 2`
    /// Lorentz indices. Color follows the signed UFO code on source half-edges
    /// and its conjugate on sink half-edges; singlets carry none.
    ///
    /// # Examples
    ///
    /// ```
    /// use feynkit_model::{HalfEdgeIndexKind, Model};
    /// use linnet::half_edge::involution::Flow;
    /// let model = Model::standard_model();
    /// let quark = model.particle("u").expect("the model has up quarks");
    /// let kinds: Vec<_> = quark
    ///     .half_edge_tensor_indices(Flow::Sink)
    ///     .into_iter()
    ///     .map(|slot| slot.kind)
    ///     .collect();
    /// assert_eq!(kinds, [HalfEdgeIndexKind::Bispinor, HalfEdgeIndexKind::Antifundamental]);
    /// ```
    #[must_use]
    pub fn half_edge_tensor_indices(&self, flow: Flow) -> Vec<HalfEdgeIndexSlot> {
        let spin_kind = if self.spin % 2 == 0 {
            HalfEdgeIndexKind::Bispinor
        } else {
            HalfEdgeIndexKind::Lorentz
        };
        let spin_count = if self.spin > 1 {
            usize::try_from(self.spin / 2).expect("a positive spin code halves to a usize")
        } else {
            0
        };
        let ordinal = |index: usize| (spin_count > 1).then_some(index + 1);
        let spin = (0..spin_count).map(|index| HalfEdgeIndexSlot {
            kind: spin_kind,
            ordinal: ordinal(index),
        });
        let color = HalfEdgeIndexKind::from_ufo_color(self.color).map(|kind| HalfEdgeIndexSlot {
            kind: match flow {
                Flow::Source => kind,
                Flow::Sink => kind.dual(),
            },
            ordinal: None,
        });
        spin.chain(color).collect()
    }
}

#[cfg(test)]
mod tests {
    use super::HalfEdgeIndexKind::{
        Adjoint, Antifundamental, Antisextet, Bispinor, Fundamental, Lorentz, Sextet,
    };
    use super::*;
    use crate::Model;

    fn kinds(particle: &Particle, flow: Flow) -> Vec<HalfEdgeIndexKind> {
        particle
            .half_edge_tensor_indices(flow)
            .into_iter()
            .map(|slot| slot.kind)
            .collect()
    }

    fn with_codes(spin: i64, color: i64) -> Particle {
        let model = Model::standard_model();
        let mut particle = model.particle("a").unwrap().clone();
        particle.spin = spin;
        particle.color = color;
        particle
    }

    #[test]
    fn standard_model_particles_carry_canonical_indices() {
        let model = Model::standard_model();
        let particle = |name| model.particle(name).unwrap();
        for flow in [Flow::Source, Flow::Sink] {
            assert_eq!(kinds(particle("a"), flow), [Lorentz]);
            assert_eq!(kinds(particle("g"), flow), [Lorentz, Adjoint]);
            assert_eq!(kinds(particle("e-"), flow), [Bispinor]);
            assert_eq!(kinds(particle("H"), flow), []);
        }
        assert_eq!(kinds(particle("u"), Flow::Source), [Bispinor, Fundamental]);
        assert_eq!(
            kinds(particle("u"), Flow::Sink),
            [Bispinor, Antifundamental]
        );
        assert_eq!(
            kinds(particle("u~"), Flow::Source),
            [Bispinor, Antifundamental]
        );
        assert_eq!(kinds(particle("u~"), Flow::Sink), [Bispinor, Fundamental]);
    }

    #[test]
    fn ghosts_sextets_and_spin_two_follow_their_codes() {
        assert_eq!(kinds(&with_codes(-1, 8), Flow::Source), [Adjoint]);
        assert_eq!(kinds(&with_codes(1, 6), Flow::Source), [Sextet]);
        assert_eq!(kinds(&with_codes(1, 6), Flow::Sink), [Antisextet]);
        assert_eq!(kinds(&with_codes(1, -6), Flow::Source), [Antisextet]);
        assert_eq!(kinds(&with_codes(1, -6), Flow::Sink), [Sextet]);
        let graviton = with_codes(5, 1).half_edge_tensor_indices(Flow::Source);
        assert_eq!(
            graviton,
            [1, 2].map(|ordinal| HalfEdgeIndexSlot {
                kind: Lorentz,
                ordinal: Some(ordinal)
            })
        );
        let locals: Vec<_> = graviton
            .iter()
            .map(HalfEdgeIndexSlot::local_index)
            .collect();
        assert_eq!(locals, [1, 2]);
    }

    #[test]
    fn unique_families_take_the_first_local_index() {
        let model = Model::standard_model();
        let gluon = model.particle("g").unwrap();
        for flow in [Flow::Source, Flow::Sink] {
            let slots = gluon.half_edge_tensor_indices(flow);
            assert!(slots.iter().all(|slot| slot.ordinal.is_none()));
            assert!(slots.iter().all(|slot| slot.local_index() == 1));
        }
    }

    #[test]
    fn edge_typst_dicts_carry_spin_and_color_codes() {
        let model = Model::standard_model();
        for (name, codes) in [
            ("a", "spin: 3, color: 1"),
            ("g", "spin: 3, color: 8"),
            ("e-", "spin: 2, color: 1"),
            ("u", "spin: 2, color: 3"),
            ("u~", "spin: 2, color: -3"),
            ("H", "spin: 1, color: 1"),
        ] {
            let dict = model
                .particle(name)
                .unwrap()
                .generate_edge_typst_dict(&model);
            assert!(dict.contains(codes), "{name}: {dict}");
        }
    }
}
