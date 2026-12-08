pub mod improvement;

use bincode_trait_derive::{Decode, Encode};
use eyre::{ensure, eyre};
use rug::Rational;
use schemars::JsonSchema;
use serde::{Deserialize, Deserializer, Serialize};
use spenso::algebra::{algebraic_traits::IsZero, complex::Complex};
use tabled::{builder::Builder, settings::Style};
use tracing::debug;
use typed_index_collections::TiVec;

use crate::momentum::Energy;
use crate::{
    DependentMomentaConstructor, GammaLoopContext,
    graph::Graph,
    momentum::sample::{ExternalFourMomenta, ExternalIndex},
    momentum::signature::ExternalSignature,
    momentum::{
        self, Dep, ExternalMomenta, FourMomentum, Helicity, Polarization, Rotatable, SignOrZero,
    },
    settings::runtime::kinematic::improvement::{PhaseSpaceImprovementSettings, improve_ps},
    utils::{
        ArbPrec, F, FloatLike, RuntimeCache, SamplingPrecision, f128,
        serde_utils::{IsDefault, is_float},
    },
};
use color_eyre::{Result, Section};

#[cfg_attr(feature = "python", pyo3::pyclass(from_py_object))]
#[derive(Debug, Clone, Serialize, Encode, Decode, PartialEq, JsonSchema)]
#[trait_decode(trait= GammaLoopContext)]
#[serde(default, deny_unknown_fields)]
pub struct KinematicsSettings {
    /// Center-of-mass energy used to normalize and construct external momenta.
    #[serde(skip_serializing_if = "is_float::<64>")]
    pub e_cm: f64,
    /// External momentum and helicity configuration evaluated by the integrand.
    #[serde(skip_serializing_if = "IsDefault::is_default")]
    pub externals: Externals,
}

#[derive(Debug, Default, Deserialize)]
#[serde(default, deny_unknown_fields)]
struct KinematicsSettingsParser {
    pub e_cm: Option<f64>,
    pub externals: Externals,
}

impl<'de> Deserialize<'de> for KinematicsSettings {
    fn deserialize<D>(deserializer: D) -> Result<Self, D::Error>
    where
        D: Deserializer<'de>,
    {
        let KinematicsSettingsParser { e_cm, externals } =
            KinematicsSettingsParser::deserialize(deserializer)?;

        let e_cm = e_cm.unwrap_or_else(|| externals.sane_e_cm_value().0);

        Ok(Self { e_cm, externals })
    }
}

impl KinematicsSettings {
    pub fn random(graph: &Graph, model: &crate::model::Model, seed: u64) -> Self {
        Self {
            e_cm: 64.,
            externals: graph.random_externals(model, seed),
        }
    }
}

impl Default for KinematicsSettings {
    fn default() -> Self {
        Self {
            e_cm: 64.,
            externals: Externals::default(),
        }
    }
}

#[derive(Serialize, Deserialize, Debug, Clone, PartialEq, Encode, Decode, JsonSchema)]
// #[trait_decode(trait= GammaLoopContext)]
#[serde(tag = "type", content = "data")]
#[serde(deny_unknown_fields)]
pub enum Externals {
    /// Use one fixed list of external momenta and helicities for every evaluation.
    #[serde(rename = "constant")]
    Constant {
        /// External four-momenta; exactly one entry may be marked dependent.
        momenta: Vec<ExternalMomenta<F<f64>>>,
        /// Helicity assigned to each external particle in process order.
        helicities: Vec<Helicity>,
        /// Optional on-shell phase-space improvement applied before evaluation.
        #[serde(default, skip_serializing_if = "IsDefault::is_default")]
        improvement_settings: PhaseSpaceImprovementSettings,
        // must be set in warmup, but is tied to the constant
        #[serde(skip)]
        f_64_cache: Option<TiVec<ExternalIndex, FourMomentum<F<f64>>>>,
        #[serde(skip)]
        f_128_cache: Option<TiVec<ExternalIndex, FourMomentum<F<f128>>>>,
        // Unlike the historical caches above, this new transient field writes
        // no bytes, preserving the layout of existing saved state archives.
        #[serde(skip)]
        arb_cache: RuntimeCache<TiVec<ExternalIndex, FourMomentum<F<ArbPrec>>>>,
    },
    // add different type of pdfs here when needed
}

impl Externals {
    /// Whether any independent external energy has a nonzero imaginary part.
    pub fn has_imaginary_energy(&self) -> bool {
        let Self::Constant { momenta, .. } = self;
        momenta.iter().any(
            |p| matches!(p, ExternalMomenta::ComplexEnergy((energy, ..)) if energy[1].0 != 0.0),
        )
    }

    /// Resolve the constant imaginary shifts exactly, including the dependent leg.
    /// Empty for real configurations. Spatial sampling only needs the real coordinates.
    pub(crate) fn imaginary_energies(
        &self,
        signature: &ExternalSignature,
    ) -> Result<Vec<Rational>> {
        if !self.has_imaginary_energy() {
            return Ok(Vec::new());
        }
        let Self::Constant { momenta, .. } = self;
        ensure!(
            momenta.len() == signature.len(),
            "expected {} external momenta, got {}",
            signature.len(),
            momenta.len()
        );
        let mut energies = Vec::with_capacity(momenta.len());
        let mut sum = Rational::new();
        let mut dependent = None;
        for (index, (momentum, sign)) in momenta
            .iter()
            .zip(signature.to_momtrop_format())
            .enumerate()
        {
            let energy = match momentum {
                ExternalMomenta::ComplexEnergy(([_, im], ..)) => im
                    .exact_settings_rational()
                    .ok_or_else(|| eyre!("nonfinite imaginary energy on external leg {index}"))?,
                ExternalMomenta::Independent(_) => Rational::new(),
                ExternalMomenta::Dependent(_) => {
                    ensure!(
                        dependent.is_none() && sign != 0,
                        "expected one signed dependent external momentum"
                    );
                    dependent = Some((index, sign));
                    Rational::new()
                }
            };
            sum += Rational::from(&energy * sign as i64);
            energies.push(energy);
        }
        let (index, sign) = dependent.ok_or_else(|| {
            eyre!("complex external energies require one dependent external momentum")
        })?;
        energies[index] = sum * -(sign as i64);
        Ok(energies)
    }

    pub fn sane_e_cm_value(&self) -> F<f64> {
        match self {
            Externals::Constant { momenta, .. } => {
                let mut sum = F(0.0);
                let mut num_non_zero = 0;

                for m in momenta {
                    if let Some(mut components) = m.real_components() {
                        if let ExternalMomenta::ComplexEnergy(([re, im], ..)) = m {
                            components[0] = F(re.0.hypot(im.0));
                        }
                        for c in components {
                            if !c.is_zero() {
                                sum += c.abs();
                                num_non_zero += 1;
                            }
                        }
                    }
                }

                if num_non_zero > 0 {
                    sum / F(num_non_zero as f64)
                } else {
                    F(64.0) // default value for vacuum amplitudes
                }
            }
        }
    }
}

impl Rotatable for Externals {
    fn rotate(&self, rotation: &momentum::Rotation) -> Self {
        match self {
            Externals::Constant {
                momenta,
                helicities,
                f_64_cache,
                f_128_cache,
                arb_cache,
                improvement_settings,
            } => {
                let momenta = momenta.iter().map(|m| m.rotate(rotation)).collect();
                let mut rotated_arb = RuntimeCache::default();
                if let Some(cache) = arb_cache.as_ref() {
                    rotated_arb.set(cache.iter().map(|m| m.rotate(rotation)).collect());
                }
                Externals::Constant {
                    momenta,
                    helicities: helicities.clone(),
                    improvement_settings: improvement_settings.clone(),
                    arb_cache: rotated_arb,
                    f_64_cache: f_64_cache
                        .as_ref()
                        .map(|cache| cache.iter().map(|m| m.rotate(rotation)).collect()),
                    f_128_cache: f_128_cache
                        .as_ref()
                        .map(|cache| cache.iter().map(|m| m.rotate(rotation)).collect()),
                }
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Encode, Decode)]
#[trait_decode(trait= GammaLoopContext)]
pub enum Polarizations {
    Constant {
        polarizations: Vec<Polarization<Complex<F<f64>>>>,
    },
    None,
}

impl Rotatable for Polarizations {
    fn rotate(&self, rotation: &momentum::Rotation) -> Self {
        match self {
            Polarizations::Constant { polarizations } => {
                let polarizations = polarizations.iter().map(|p| p.rotate(rotation)).collect();
                Polarizations::Constant { polarizations }
            }
            Polarizations::None => Polarizations::None,
        }
    }
}

use thiserror::Error;

#[derive(Error, Debug)]
pub enum ExternalsValidationError {
    #[error("Invalid complex external energy configuration")]
    InvalidComplexEnergies,
    #[error("There should be exactly one dependent external momentum")]
    WrongNumberOfDependentMomenta,
    #[error("Found {0} momenta, expected {1}")]
    WrongNumberOfMomentaExpected(usize, usize),
    #[error("Found {0} helicities, expected {1}")]
    WrongNumberOfHelicities(usize, usize),
    #[error("Massless vector cannot have zero helicity: pos {0}")]
    MasslessVectorZeroHelicity(usize),
    #[error("Spinors cannot have zero helicity at pos {0}")]
    SpinorZeroHelicity(usize),
    #[error("Scalars cannot have non-zero helicity at pos {0}")]
    ScalarNonZeroHelicity(usize),
    #[error("{0} is an Unsuported external spin for pos {0}")]
    UnsupportedSpin(isize, usize),
}

impl Externals {
    pub fn validate_helicities(
        &self,
        spins: &[(isize, bool)],
    ) -> Result<(), ExternalsValidationError> {
        match self {
            Externals::Constant { helicities, .. } => {
                if helicities.len() == spins.len() {
                    for (i, (h, (s, is_massless))) in
                        helicities.iter().zip(spins.iter()).enumerate()
                    {
                        let Helicity::Signed(h) = h else {
                            continue;
                        };
                        match *s {
                            1 => {
                                if !h.is_zero() {
                                    return Err(ExternalsValidationError::ScalarNonZeroHelicity(i));
                                }
                            }
                            2 => {
                                if h.is_zero() {
                                    return Err(ExternalsValidationError::SpinorZeroHelicity(i));
                                }
                            }
                            3 => {
                                if h.is_zero() && *is_massless {
                                    return Err(
                                        ExternalsValidationError::MasslessVectorZeroHelicity(i),
                                    );
                                }
                            }
                            s => return Err(ExternalsValidationError::UnsupportedSpin(s, i)),
                        }
                    }
                    Ok(())
                } else {
                    Err(ExternalsValidationError::WrongNumberOfHelicities(
                        helicities.len(),
                        spins.len(),
                    ))
                }
            }
        }
    }

    pub fn set_dependent_at_end(
        &mut self,
        signature: &ExternalSignature,
    ) -> Result<(), ExternalsValidationError> {
        let Self::Constant { momenta, .. } = self;
        if momenta.len() + 1 == signature.len()
            && momenta
                .iter()
                .all(|p| !matches!(p, ExternalMomenta::Dependent(_)))
        {
            momenta.push(ExternalMomenta::Dependent(Dep::Dep));
            return Ok(());
        }
        let imaginary = self
            .imaginary_energies(signature)
            .map_err(|_| ExternalsValidationError::InvalidComplexEnergies)?;
        match self {
            Externals::Constant { momenta, .. } => {
                let mut sum: FourMomentum<F<f128>> = FourMomentum::from([F(0.0); 4]).higher();
                let mut pos_dep = 0;
                let mut n_dep = 0;

                let mut dependent_sign = SignOrZero::Plus;

                for ((i, m), s) in momenta.iter().enumerate().zip(signature.iter()) {
                    if let Some(a) = m.real_components().map(FourMomentum::from) {
                        sum -= *s * a.higher();
                    } else {
                        pos_dep = i;
                        n_dep += 1;
                        dependent_sign = *s;
                    }
                }
                if n_dep == 1 {
                    let real = dependent_sign * sum.lower();
                    momenta[pos_dep] = if imaginary.is_empty() {
                        real.into()
                    } else {
                        let [e, x, y, z] = real.into();
                        ExternalMomenta::ComplexEnergy((
                            [e, F::from_settings_rational(&imaginary[pos_dep])],
                            x,
                            y,
                            z,
                        ))
                    };
                    let len = momenta.len();
                    momenta[len - 1] = ExternalMomenta::Dependent(Dep::Dep);
                } else if n_dep == 0 {
                    debug!("No dependent momentum found, adding the sum at the end");
                    momenta.push(ExternalMomenta::Dependent(Dep::Dep));
                } else {
                    return Err(ExternalsValidationError::WrongNumberOfDependentMomenta);
                }

                let len = momenta.len();
                if len == signature.len() {
                    Ok(())
                } else {
                    Err(ExternalsValidationError::WrongNumberOfMomentaExpected(
                        len - 1,
                        signature.len() - 1,
                    ))
                }
            }
        }
    }

    /// Complete conserved amplitude momenta at the requested precision.
    pub fn complex_amplitude_momenta<T: FloatLike>(
        &self,
        signature: &ExternalSignature,
    ) -> Result<ExternalFourMomenta<F<T>, Complex<F<T>>>> {
        let imaginary = self.imaginary_energies(signature)?;
        let momenta =
            self.get_dependent_externals::<T>(DependentMomentaConstructor::Amplitude(signature))?;
        Ok(momenta
            .into_iter()
            .enumerate()
            .map(|(leg, p)| {
                let im = imaginary
                    .get(leg)
                    .map_or_else(|| p.temporal.value.zero(), F::from_settings_rational);
                FourMomentum {
                    temporal: Energy {
                        value: Complex::new(p.temporal.value, im),
                    },
                    spatial: p.spatial,
                }
            })
            .collect())
    }

    /// Real coordinates used by the spatial sampler. Use `complex_amplitude_momenta`
    /// for the full energy of an analytically continued amplitude.
    #[inline(never)]
    // #[comemo::memoize]
    pub fn get_dependent_externals<T: FloatLike>(
        &self,
        dependent_momenta_constructor: DependentMomentaConstructor,
    ) -> Result<ExternalFourMomenta<F<T>>>
// where
    //     T::Higher: PrecisionUpgradable<Lower = T> + FloatLike,
    {
        if let Some(cached) = T::try_extract_externals_from_cache(self) {
            return Ok(cached.clone());
        }
        // Sampling has no separate improved-kinematics cache. Round the original
        // Arb authority once, so its surface geometry uses the same improved
        // externals as the canonical physical draw, including after rotations.
        if T::sampling_precision() == SamplingPrecision::Fixed256
            && let Some(cached) = ArbPrec::try_extract_externals_from_cache(self)
        {
            return cached
                .iter()
                .map(|p| {
                    Ok(FourMomentum::from([
                        F::from_arb(&p.temporal.value.0)?,
                        F::from_arb(&p.spatial.px.0)?,
                        F::from_arb(&p.spatial.py.0)?,
                        F::from_arb(&p.spatial.pz.0)?,
                    ]))
                })
                .collect();
        }

        match self {
            Externals::Constant { momenta, .. } => {
                match dependent_momenta_constructor {
                    DependentMomentaConstructor::Amplitude(external_signature) => {
                        if external_signature.is_empty() {
                            return Ok(vec![].into());
                        }

                        let mut sum: FourMomentum<F<T>> = FourMomentum::from([
                            F::<T>::from_f64(0.0),
                            F::from_f64(0.0),
                            F::from_f64(0.0),
                            F::from_f64(0.0),
                        ]);
                        // .higher();
                        let mut pos_dep = external_signature.len() - 1;

                        let mut dependent_sign = SignOrZero::Plus;

                        let mut dependent_momenta = vec![];

                        if momenta.len() != external_signature.len() {
                            return Err(eyre!(
                                "External Momentum in input do not match the number of externals"
                            ))
                            .with_note(|| {
                                let mut table = Builder::new();
                                for m in momenta {
                                    match m {
                                        ExternalMomenta::Dependent(_) => {
                                            table.push_record(["Dependent"])
                                        }
                                        ExternalMomenta::ComplexEnergy((e, x, y, z)) => table
                                            .push_record([
                                                format!("{} + {}i", e[0], e[1]),
                                                x.to_string(),
                                                y.to_string(),
                                                z.to_string(),
                                            ]),
                                        ExternalMomenta::Independent([e, x, y, z]) => table
                                            .push_record([
                                                e.to_string(),
                                                x.to_string(),
                                                y.to_string(),
                                                z.to_string(),
                                            ]),
                                    }
                                }
                                format!(
                                    "External momenta: \n{}\n{}",
                                    table.build().with(Style::rounded()),
                                    external_signature
                                )
                            });
                        }

                        for ((i, m), s) in momenta.iter().enumerate().zip(external_signature.iter())
                        {
                            if let Some(a) = m.real_components().map(FourMomentum::from) {
                                // println!("external{i}: {}", a);
                                let a = FourMomentum::<F<T>>::from_ff64(&a);
                                sum -= *s * a.clone(); //.higher();
                                dependent_momenta.push(a);
                            } else {
                                pos_dep = i;
                                dependent_sign = *s;
                                dependent_momenta.push(sum.clone()); //.lower());
                            }
                        }

                        dependent_momenta[pos_dep] = dependent_sign * sum; //.lower();
                        let res = dependent_momenta.into();

                        Ok(res)
                    }
                    //DependentMomentaConstructor::CrossSection {
                    //    external_connections,
                    //} => {
                    //    assert_eq!(external_connections.len(), momenta.len());

                    //    // set all_to_zero
                    //    let mut dependent_momenta = (0..momenta.len() * 2)
                    //        .map(|_| {
                    //            FourMomentum::<F<T>>::from_ff64(&FourMomentum::from([F(0.0); 4]))
                    //        })
                    //        .collect::<ExternalFourMomenta<F<T>>>();

                    //    let incoming_momenta = momenta
                    //        .iter()
                    //        .map(|m| {
                    //            FourMomentum::<F<T>>::from_ff64(
                    //                &FourMomentum::try_from(*m)
                    //                    .expect("dependent momenta in cross section not allowed"),
                    //            )
                    //        })
                    //        .collect_vec();

                    //    for (external_connection, incoming_momentum) in
                    //        external_connections.iter().zip(incoming_momenta)
                    //    {
                    //        dependent_momenta[external_connection.incoming_index] =
                    //            incoming_momentum.clone();
                    //        dependent_momenta[external_connection.outgoing_index] =
                    //            incoming_momentum;
                    //    }

                    //    Ok(dependent_momenta)
                    //}
                    DependentMomentaConstructor::CrossSection => {
                        // LU validates its real-energy domain at warm-up. The spatial
                        // sampler uses this same real projection for every precision.
                        let dependent_momenta = momenta
                            .iter()
                            .map(|m| {
                                let components = m.real_components().ok_or_else(|| {
                                    eyre!("dependent momenta are not supported for cross sections")
                                })?;
                                Ok(FourMomentum::<F<T>>::from_ff64(&FourMomentum::from(
                                    components,
                                )))
                            })
                            .collect::<Result<ExternalFourMomenta<F<T>>>>()?;
                        Ok(dependent_momenta)
                    }
                }
            }
        }
    }

    #[allow(unused_variables)]
    #[inline]
    /// Independent real coordinates for spatial sampling.
    pub fn get_indep_externals(&self) -> Vec<FourMomentum<F<f64>>> {
        match self {
            Externals::Constant {
                momenta,
                helicities,
                ..
            } => {
                let momenta: Vec<FourMomentum<_>> = momenta
                    .iter()
                    .filter_map(|e| e.real_components().map(FourMomentum::from))
                    .collect();
                momenta
            }
        }
    }

    pub(crate) fn get_helicities(&self) -> &[Helicity] {
        match self {
            Externals::Constant { helicities, .. } => helicities,
        }
    }

    pub(crate) fn _pdf(&self, _x_space_point: &[F<f64>]) -> F<f64> {
        match self {
            Externals::Constant { .. } => F(1.0),
        }
    }

    pub fn improve_and_cache(
        &mut self,
        constructor: DependentMomentaConstructor,
        masses: &TiVec<ExternalIndex, F<f64>>,
        e_cm: &F<f64>,
    ) -> Result<()> {
        // Recompute from the supplied momenta, including after direct Rust
        // edits. Reading an old improved cache would conceal those changes.
        let Self::Constant {
            f_64_cache,
            f_128_cache,
            arb_cache,
            ..
        } = self;
        *f_64_cache = None;
        *f_128_cache = None;
        arb_cache.invalidate();
        let dep_momenta_f64 = self.get_dependent_externals::<f64>(constructor)?;
        let dep_momenta_f128 = self.get_dependent_externals::<f128>(constructor)?;
        let dep_momenta_arb = self.get_dependent_externals::<ArbPrec>(constructor)?;

        match constructor {
            DependentMomentaConstructor::Amplitude(signature) => match self {
                Externals::Constant {
                    improvement_settings,
                    f_64_cache,
                    f_128_cache,
                    arb_cache,
                    ..
                } => {
                    let improved_f64 = improve_ps(
                        &dep_momenta_f64,
                        masses,
                        signature,
                        e_cm,
                        improvement_settings,
                    )?;

                    let upcasted_masses = masses.iter().map(|m| F::<f128>::from_ff64(*m)).collect();

                    let improved_f128 = improve_ps(
                        &dep_momenta_f128,
                        &upcasted_masses,
                        signature,
                        &F::<f128>::from_ff64(*e_cm),
                        improvement_settings,
                    )?;
                    let arb_masses = masses
                        .iter()
                        .map(|mass| F::<ArbPrec>::from_ff64(*mass))
                        .collect();
                    let improved_arb = improve_ps(
                        &dep_momenta_arb,
                        &arb_masses,
                        signature,
                        &F::<ArbPrec>::from_ff64(*e_cm),
                        improvement_settings,
                    )?;
                    *f_64_cache = Some(improved_f64);
                    *f_128_cache = Some(improved_f128);
                    arb_cache.set(improved_arb);
                    Ok(())
                }
            },
            // todo, improve the on-shellness
            DependentMomentaConstructor::CrossSection { .. } => Ok(()),
        }
    }
}

#[test]
fn complex_external_energy_conservation_and_round_trip() {
    let settings: KinematicsSettings = toml::from_str(
        r#"
[externals]
type = "constant"
[externals.data]
momenta = [[[2.0,1e16],0.0,0.0,0.0],"dependent",[[1.0,0.1],0.0,0.0,0.0]]
helicities = [0,0,0]
"#,
    )
    .unwrap();
    let signature = [1_i8, -1, 1].into_iter().collect();
    let energies = settings.externals.imaginary_energies(&signature).unwrap();
    assert_eq!(
        energies[1],
        Rational::from(10_000_000_000_000_000_i64) + Rational::from((1, 10))
    );
    let full = settings
        .externals
        .complex_amplitude_momenta::<ArbPrec>(&signature)
        .unwrap();
    assert_eq!(
        full[ExternalIndex(1)].temporal.value.im,
        F::from_settings_rational(&energies[1])
    );
    assert_eq!(full[ExternalIndex(1)].temporal.value.re, F::from_f64(3.0));
    let restored: KinematicsSettings =
        toml::from_str(&toml::to_string(&settings).unwrap()).unwrap();
    assert_eq!(settings, restored);
}

#[test]
fn external_inv() {
    let mut ext = Externals::Constant {
        momenta: vec![[F(1.), F(2.), F(3.), F(4.)].into(); 3],
        helicities: vec![Helicity::PLUS; 4],
        f_64_cache: None,
        f_128_cache: None,
        arb_cache: Default::default(),
        improvement_settings: PhaseSpaceImprovementSettings::default(),
    };

    let signs: ExternalSignature = [1i8, 1, 1, 1].into_iter().collect();
    ext.set_dependent_at_end(&signs).unwrap();

    let momenta = vec![
        ExternalMomenta::Dependent(Dep::Dep),
        [F(1.), F(2.), F(3.), F(4.)].into(),
        [F(1.), F(2.), F(3.), F(4.)].into(),
        [F(-3.), F(-6.), F(-9.), F(-12.)].into(),
    ];
    let mut ext2 = Externals::Constant {
        momenta,
        helicities: vec![Helicity::PLUS; 4],
        f_64_cache: None,
        f_128_cache: None,
        arb_cache: Default::default(),
        improvement_settings: PhaseSpaceImprovementSettings::default(),
    };

    ext2.set_dependent_at_end(&signs).unwrap();

    assert_eq!(ext, ext2);
}

impl Default for Externals {
    fn default() -> Self {
        Externals::Constant {
            momenta: vec![],
            helicities: vec![],
            f_64_cache: None,
            f_128_cache: None,
            arb_cache: Default::default(),
            improvement_settings: PhaseSpaceImprovementSettings::default(),
        }
    }
}
