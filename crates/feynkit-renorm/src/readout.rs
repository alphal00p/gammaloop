//! Laurent data of classes on fingerprint samples and the readouts of the
//! order-`l` recipe (port of the oracle's `laurent` module).
//!
//! A loop back-end returns the local ultraviolet data of a graph `G` with `L`
//! loops as exact values on the samples of a fingerprinter:
//!
//! ```text
//! K_f T G = (i / (16 pi^2))^L  sum_{r >= 0, k}  c[r, k]  eta^r / eps^k
//! ```
//!
//! with `d = 4 - 2 eps` and `eta` the evanescent tag. [`Laurent`] holds the map
//! `(r, k) -> c[r, k]` (one value per sample in `GF(p)`) and the loop number
//! `L` (the units). Ultraviolet back-ends return keys `k >= 1`; an exact
//! back-end ([`Laurent::exact`]) also returns `k <= 0`.
//!
//! # Transcendental channel
//!
//! The coefficients are the rational parts. A coefficient that is not rational is a polynomial in named transcendental
//! monomials (`"zeta3"`, `"L"`, `"gE"`, `"logM"`, ...): [`Laurent::transcendental`] maps each monomial to its own `(r,
//! k) -> values`. A readout may contain a monomial only at a key where THE class rule admits it
//! ([`crate::constants::ClassAdmission`]: `zeta3` at three loops, by scheme, ghost number and key), checked per key
//! BEFORE the keys are summed; any other non-zero monomial is refused by name with its key
//! ([`ReadoutError::NonLocal`]), never dropped.
//!
//! # Order units
//!
//! At order `l` a graph with `L < l` loops carries the remaining
//! `(1/(16 pi^2))^(l - L)` in its counterterm vertices; its value in the units
//! `(i/(16 pi^2))^l` of the order is `(-i)^(l - L)` times its own data
//! ([`Laurent::in_order`]).
//!
//! # Readouts
//!
//! | readout | value |
//! |---|---|
//! | [`Readout::pole`]`(j)` | `K` (`eta = eps` first) at `eps^-j`: `sum_{k - r = j} c[r, k]`, `j >= 1` |
//! | [`Readout::finite`] | the finite read-off of bookkeeping B: `sum_{r = k >= 1} c[r, k]` |
//! | [`Readout::kf`]`(r, k)` | one key `c[r, k]` (for `k <= 0` it needs exact data) |
//! | [`Readout::at_eta_eps`]`(n)` | the coefficient of `eps^n` at `eta = eps`: `sum_{r - k = n} c[r, k]`; exact data for `n >= 0` |
//! | [`Readout::constant`] | DIRECT data only ([`crate::direct`]): the projected constant `c[0, 0]` of data certified `complete` |
//!
//! # Direct data
//!
//! [`Laurent::form`] states the form of the data ([`DataForm`]; every constructor makes tagged data, direct data are
//! stamped with [`Laurent::with_form`]). On DIRECT data (keys `(0, k)`, no tag) `pole(j)` is `c[0, j]` and
//! [`Readout::constant`] is `c[0, 0]` under the certificate `complete` only; B\*'s `finite()`, `at_eta_eps(n)` and every
//! `kf(r, k)` other than a pole key `kf(0, k >= 1)` are refused on direct data, and `constant()` on tagged data; two
//! forms are never added ([`Laurent::add`]).
//!
//! At `l = 1` (keys `k = 1` only) [`POLE`] is `c[0, 1] = N0` and [`BREAKING`]
//! is `c[1, 1] = N1`.

use std::collections::{BTreeMap, BTreeSet};

use thiserror::Error;

use crate::direct::DataForm;
use crate::exact::PrimeField;

/// The name of the rational channel.
pub const RATIONAL: &str = "1";

/// Keys `(r, k)` of `eta^r / eps^k`.
pub type Key = (i32, i32);

/// Values per key (one value per sample).
pub type Channel = BTreeMap<Key, Vec<u64>>;

/// Errors of the readouts.
#[derive(Debug, Error, Clone, PartialEq, Eq)]
pub enum ReadoutError {
    /// A transcendental monomial the order does not admit (a logarithm, `gamma_E`,
    /// a master constant: a non-local remainder or an unsubtracted subgraph).
    #[error("{readout}: the monomial {monomial:?} is not admitted at the key {key:?} (allowed there: {allowed:?})")]
    NonLocal {
        /// The readout.
        readout: String,
        /// The monomial.
        monomial: String,
        /// The key `(r, k)` at which it is non-zero.
        key: Key,
        /// The monomials admitted at that key ([`crate::constants::ClassAdmission`]).
        allowed: Vec<String>,
    },
    /// A readout that needs complete finite parts on data without them.
    #[error(
        "{0} needs complete finite parts (exact data); the data come from a back-end without them"
    )]
    Bookkeeping(String),
    /// Incompatible data (loop number, prime or number of samples).
    #[error("incompatible Laurent data: {0}")]
    Incompatible(String),
    /// An invalid argument (a pole order `j < 1`, `r < 0`, a channel named `"1"`, ...).
    #[error("invalid: {0}")]
    Invalid(String),
    /// A readout of one form on data of the other, a constant without its certificate, two forms in one sum
    /// ([`crate::direct`]); the text starts with the refusal's name.
    #[error("{0}")]
    Form(String),
    /// The constants of an order are not stated.
    #[error("the constants allowed at order {0} are not stated (the class rule is stated through order 3; four loops need their own rule)")]
    NotStated(u32),
}

/// Local ultraviolet data on samples:
/// `K_f T G = (i/(16 pi^2))^loops sum c[r, k] eta^r / eps^k` (module
/// documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Laurent {
    /// The loop number (the units).
    pub loops: u32,
    /// The prime field of the values.
    pub field: PrimeField,
    /// The number of samples.
    pub n: usize,
    /// The rational parts `c[r, k]` (crate-private: the stamp invariant).
    pub(crate) coefficients: Channel,
    /// The parts of each transcendental monomial (crate-private).
    pub(crate) transcendental: BTreeMap<String, Channel>,
    /// Every coefficient through `eps^0` (`k <= 0` included) is present.
    pub exact: bool,
    /// The form of the data: tagged (B\*) unless stamped direct ([`Laurent::with_form`], which admits every key under
    /// the stamp: THE invariant of direct data, held at construction; crate-private).
    pub(crate) form: DataForm,
}

impl Laurent {
    /// Data with rational coefficients only (values reduced mod `p`).
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Incompatible`] for a key with a number of values other than `n`.
    pub fn new(
        loops: u32,
        field: PrimeField,
        n: usize,
        coefficients: Channel,
        exact: bool,
    ) -> Result<Self, ReadoutError> {
        Self::with_transcendental(loops, field, n, coefficients, BTreeMap::new(), exact)
    }

    /// NEW data with rational coefficients, stamped ONCE at construction: the one public stamp (a source or a
    /// synthetic test builds its data stamped from numbers); data already built are never restamped from outside the
    /// crate ([`Laurent::with_form`] is crate-private: no public restamping at all).
    ///
    /// Every SUPPLIED key is admitted by the stamp, zero-valued ones included (an explicit zero bypassed the key rule,
    /// which [`Laurent::admit_stamp`] applies to non-zero keys only): direct data built here carry no explicit `(0,
    /// 0)` slot without the certificate, no key of a convergent root, no `r != 0` key and no key outside `0..=loops`,
    /// whatever its value; an ABSENT key is not supplied and is not checked.
    ///
    /// # Errors
    ///
    /// As [`Laurent::new`]; the stamp's refusals ([`Laurent::admit_stamp`]); the same refusals for a supplied key with
    /// a zero value ([`ReadoutError::Form`], naming the key and the channel).
    pub fn new_stamped(
        loops: u32,
        field: PrimeField,
        n: usize,
        coefficients: Channel,
        exact: bool,
        form: DataForm,
    ) -> Result<Self, ReadoutError> {
        let lau = Self::new(loops, field, n, coefficients, exact)?.with_form(form)?;
        lau.admit_supplied_keys()?;
        Ok(lau)
    }

    /// Direct data: every supplied key of every channel, whatever its value, is one the stamp admits
    /// ([`crate::direct::admit_key`]). Tagged data: nothing to check. Applied at the public construction only
    /// ([`Laurent::new_stamped`]).
    fn admit_supplied_keys(&self) -> Result<(), ReadoutError> {
        if !self.form.is_direct() {
            return Ok(());
        }
        for (name, per) in self.channels() {
            for &(r, k) in per.keys() {
                crate::direct::admit_key(self.form, r, k, self.loops).map_err(|e| {
                    ReadoutError::Form(format!(
                        "{e} (channel {name:?}: a supplied key is admitted whatever its value, an explicit zero included; refused)"
                    ))
                })?;
            }
        }
        Ok(())
    }

    /// Data with transcendental channels.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] for a channel named `"1"`,
    /// [`ReadoutError::Incompatible`] for values of the wrong length.
    pub fn with_transcendental(
        loops: u32,
        field: PrimeField,
        n: usize,
        coefficients: Channel,
        transcendental: BTreeMap<String, Channel>,
        exact: bool,
    ) -> Result<Self, ReadoutError> {
        if transcendental.contains_key(RATIONAL) {
            return Err(ReadoutError::Invalid(format!(
                "{RATIONAL:?} names the rational part, not a transcendental monomial"
            )));
        }
        let p = field.p();
        let reduce = |c: Channel| -> Result<Channel, ReadoutError> {
            c.into_iter()
                .map(|(k, v)| {
                    if v.len() != n {
                        return Err(ReadoutError::Incompatible(format!(
                            "key {k:?} has {} values for {n} samples",
                            v.len()
                        )));
                    }
                    Ok((k, v.into_iter().map(|x| x % p).collect()))
                })
                .collect()
        };
        let coefficients = reduce(coefficients)?;
        let transcendental = transcendental
            .into_iter()
            .map(|(t, c)| Ok((t, reduce(c)?)))
            .collect::<Result<_, ReadoutError>>()?;
        Ok(Laurent {
            loops,
            field,
            n,
            coefficients,
            transcendental,
            exact,
            form: DataForm::Tagged,
        })
    }

    /// `c[r, k]`, rational part (zeros if absent), of TAGGED data. Direct data are read only by the checked readouts
    /// ([`Readout::apply`], [`Laurent::checked_constant`]); their raw coefficients are crate-internal
    /// ([`Laurent::raw_coefficient`]).
    ///
    /// # Errors
    ///
    /// `RawReadOfDirectData` ([`ReadoutError::Form`]) on direct data.
    pub fn coefficient(&self, r: i32, k: i32) -> Result<Vec<u64>, ReadoutError> {
        self.refuse_raw_direct(&format!("coefficient({r}, {k})"))?;
        Ok(self.raw_coefficient(r, k))
    }

    fn refuse_raw_direct(&self, what: &str) -> Result<(), ReadoutError> {
        if self.form.is_direct() {
            return Err(ReadoutError::Form(format!(
                "RawReadOfDirectData: {what} of {} data: direct data are read only by a checked readout (refused)",
                self.form.describe()
            )));
        }
        Ok(())
    }

    /// The raw `c[r, k]` (no form check): crate-internal.
    pub(crate) fn raw_coefficient(&self, r: i32, k: i32) -> Vec<u64> {
        self.coefficients
            .get(&(r, k))
            .cloned()
            .unwrap_or_else(|| vec![0; self.n])
    }

    /// The coefficients of one channel: [`RATIONAL`] or a transcendental monomial (empty if
    /// absent). Raw (no form check): crate-internal.
    pub(crate) fn channel(&self, monomial: &str) -> Channel {
        if monomial == RATIONAL {
            self.coefficients.clone()
        } else {
            self.transcendental
                .get(monomial)
                .cloned()
                .unwrap_or_default()
        }
    }

    /// `(name, coefficients)` of the rational channel and of every transcendental monomial. Raw (no form check):
    /// crate-internal; outside the crate [`Laurent::tagged_channels`].
    pub(crate) fn channels(&self) -> Vec<(&str, &Channel)> {
        let mut out = vec![(RATIONAL, &self.coefficients)];
        out.extend(self.transcendental.iter().map(|(t, c)| (t.as_str(), c)));
        out
    }

    /// [`Laurent::channels`] of TAGGED data.
    ///
    /// # Errors
    ///
    /// `RawReadOfDirectData` on direct data.
    pub fn tagged_channels(&self) -> Result<Vec<(&str, &Channel)>, ReadoutError> {
        self.refuse_raw_direct("channels()")?;
        Ok(self.channels())
    }

    /// The transcendental monomials with a non-zero value (at `keys`, all keys
    /// if `None`).
    pub fn nonzero_monomials(&self, keys: Option<&[Key]>) -> BTreeSet<String> {
        self.transcendental
            .iter()
            .filter(|(_, per)| {
                per.iter().any(|(rk, c)| {
                    keys.is_none_or(|ks| ks.contains(rk)) && c.iter().any(|x| *x != 0)
                })
            })
            .map(|(t, _)| t.clone())
            .collect()
    }

    fn one_loop(&self) -> Result<(), ReadoutError> {
        if self.loops != 1 {
            return Err(ReadoutError::Invalid(
                "N0 and N1 are one-loop names; use coefficient(r, k)".into(),
            ));
        }
        Ok(())
    }

    /// One loop: `N0 = c[0, 1]`, the residue of the pole.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] at another loop number.
    pub fn n0(&self) -> Result<Vec<u64>, ReadoutError> {
        self.one_loop()?;
        self.coefficient(0, 1)
    }

    /// One loop: `N1 = c[1, 1]`, the coefficient of `eta / eps`.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] at another loop number.
    pub fn n1(&self) -> Result<Vec<u64>, ReadoutError> {
        self.one_loop()?;
        self.coefficient(1, 1)
    }

    fn add_into(&self, out: &mut BTreeMap<i32, Vec<u64>>, j: i32, c: &[u64]) {
        let e = out.entry(j).or_insert_with(|| vec![0; self.n]);
        for (a, b) in e.iter_mut().zip(c) {
            *a = self.field.add(*a, *b);
        }
    }

    /// `K`: `eta = eps` first, then the pole part: `{k - r: sum c[r, k]}` over
    /// `r < k` (rational part).
    pub fn k(&self) -> BTreeMap<i32, Vec<u64>> {
        let mut out = BTreeMap::new();
        for ((r, k), c) in &self.coefficients {
            if r < k {
                self.add_into(&mut out, k - r, c);
            }
        }
        out
    }

    /// `K_f`: the pole part at fixed `eta`, `eta` kept: `{(r, k): c[r, k]}` for
    /// `k > 0` (rational part).
    pub fn kf(&self) -> Channel {
        self.coefficients
            .iter()
            .filter(|((_, k), _)| *k > 0)
            .map(|(rk, c)| (*rk, c.clone()))
            .collect()
    }

    /// `K_eta = [K_f]_{eta = eps}`: `{k - r: sum c[r, k]}` over the keys with
    /// `k > 0` (rational part).
    pub fn ke(&self) -> BTreeMap<i32, Vec<u64>> {
        let mut out = BTreeMap::new();
        for ((r, k), c) in self.kf() {
            self.add_into(&mut out, k - r, &c);
        }
        out
    }

    /// Direct data: every non-zero key of every channel is one its own stamp admits ([`crate::direct::admit_key`]: no
    /// key `r != 0`, no pole beyond the loops, a constant only under its certificate, no key of a convergent root).
    /// Tagged data: nothing to check. Called on EACH operand before a sum (a sum replaces the operands' certificates)
    /// and by every readout ([`Readout::apply`]).
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Form`] naming the key and the channel.
    pub fn admit_stamp(&self) -> Result<(), ReadoutError> {
        if !self.form.is_direct() {
            return Ok(());
        }
        for (name, per) in self.channels() {
            for (&(r, k), v) in per {
                if v.iter().any(|x| *x != 0) {
                    crate::direct::admit_key(self.form, r, k, self.loops)
                        .map_err(|e| ReadoutError::Form(format!("{e} (channel {name:?})")))?;
                }
            }
        }
        Ok(())
    }

    /// The CHECKED constant `c[0, 0]` of direct data: [`Readout::constant`] read on the rational channel (the form
    /// admitted: direct data whose certificate makes a constant readable; the stamp admitted on every key; a
    /// transcendental monomial that the class rule `adm` does not admit at `(0, 0)` refused).
    ///
    /// # Errors
    ///
    /// As [`Readout::value`] (`DirectReadoutOnTaggedData`, `ConstantNotCertified`, the stamp's refusals).
    pub fn checked_constant(&self, adm: &crate::constants::ClassAdmission) -> Result<Vec<u64>, ReadoutError> {
        Readout::constant().value(self, adm)
    }

    /// The sum of two graphs' data (same samples, loop number and prime); exact
    /// iff both are. Direct operands are each admitted against their own stamp first ([`Laurent::admit_stamp`]).
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Incompatible`]; [`ReadoutError::Form`] (two forms, an operand its stamp refuses).
    pub fn add(&self, other: &Laurent) -> Result<Laurent, ReadoutError> {
        if other.loops != self.loops || other.field.p() != self.field.p() || other.n != self.n {
            return Err(ReadoutError::Incompatible(format!(
                "({}, {}, {}) + ({}, {}, {})",
                self.loops,
                self.field.p(),
                self.n,
                other.loops,
                other.field.p(),
                other.n
            )));
        }
        // two forms never meet in one sum (crate::direct::join); each direct operand admitted by its own stamp BEFORE
        // the sum replaces the certificates
        let form = crate::direct::join(self.form, other.form)
            .map_err(|e| ReadoutError::Form(e.to_string()))?;
        self.admit_stamp()?;
        other.admit_stamp()?;
        let f = &self.field;
        let add = |a: &Channel, b: &Channel| -> Channel {
            let keys: BTreeSet<Key> = a.keys().chain(b.keys()).copied().collect();
            keys.into_iter()
                .map(|k| {
                    let z = vec![0; self.n];
                    let x = a.get(&k).unwrap_or(&z);
                    let y = b.get(&k).unwrap_or(&z);
                    (k, x.iter().zip(y).map(|(u, v)| f.add(*u, *v)).collect())
                })
                .collect()
        };
        let names: BTreeSet<&String> = self
            .transcendental
            .keys()
            .chain(other.transcendental.keys())
            .collect();
        let empty = Channel::new();
        let transcendental = names
            .into_iter()
            .map(|t| {
                (
                    t.clone(),
                    add(
                        self.transcendental.get(t).unwrap_or(&empty),
                        other.transcendental.get(t).unwrap_or(&empty),
                    ),
                )
            })
            .collect();
        Ok(Laurent {
            loops: self.loops,
            field: self.field.clone(),
            n: self.n,
            coefficients: add(&self.coefficients, &other.coefficients),
            transcendental,
            exact: self.exact && other.exact,
            form,
        })
    }

    /// The data times a value of `GF(p)`.
    pub fn multiply(&self, value: u64) -> Laurent {
        let f = &self.field;
        let map = |c: &Channel| -> Channel {
            c.iter()
                .map(|(k, v)| (*k, v.iter().map(|x| f.mul(*x, value)).collect()))
                .collect()
        };
        Laurent {
            loops: self.loops,
            field: self.field.clone(),
            n: self.n,
            coefficients: map(&self.coefficients),
            transcendental: self
                .transcendental
                .iter()
                .map(|(t, c)| (t.clone(), map(c)))
                .collect(),
            exact: self.exact,
            form: self.form,
        }
    }

    /// The same data stamped with `form` (direct data: [`crate::direct`]), only if every non-zero key is one the stamp
    /// admits ([`Laurent::admit_stamp`]): direct data that contradict their stamp cannot be built. CRATE-PRIVATE (no
    /// public restamping at all; the public stamp is [`Laurent::new_stamped`], on new data), and inside the crate the
    /// initial stamp only.
    ///
    /// # Errors
    ///
    /// `Restamp`; the stamp's refusals ([`ReadoutError::Form`]).
    pub(crate) fn with_form(mut self, form: DataForm) -> Result<Laurent, ReadoutError> {
        // the INITIAL stamp only: data already stamped direct are never restamped (a `complete` over
        // `not_requested` made a constant readable; another option evaded the mixed-option join)
        if self.form.is_direct() && self.form != form {
            return Err(ReadoutError::Form(format!(
                "Restamp: data stamped {} are not restamped {} (refused)",
                self.form.describe(),
                form.describe()
            )));
        }
        self.form = form;
        self.admit_stamp()?;
        Ok(self)
    }

    /// The form of the data.
    #[must_use]
    pub fn form(&self) -> DataForm {
        self.form
    }

    /// `(name, coefficients)` of every channel AFTER the stamp is admitted ([`Laurent::admit_stamp`]): a view of
    /// admitted data. An absent key is not a constant: a direct constant is read only by
    /// [`Laurent::checked_constant`] or a [`Readout`].
    ///
    /// # Errors
    ///
    /// The stamp's refusals.
    pub fn admitted_channels(&self) -> Result<Vec<(&str, &Channel)>, ReadoutError> {
        self.admit_stamp()?;
        Ok(self.channels())
    }

    /// The data in the units `(i/(16 pi^2))^order` of order `order`:
    /// `(-i)^(order - loops)` times the data, with `i_value` the image of `i`;
    /// the loop number becomes `order`.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] for `order < loops`.
    pub fn in_order(&self, order: u32, i_value: u64) -> Result<Laurent, ReadoutError> {
        if order < self.loops {
            return Err(ReadoutError::Invalid(format!(
                "a graph with {} loops has no data at order {order}",
                self.loops
            )));
        }
        let shift = order - self.loops;
        if shift == 0 {
            return Ok(self.clone());
        }
        let factor = self
            .field
            .pow(self.field.neg(i_value % self.field.p()), u64::from(shift));
        let mut out = self.multiply(factor);
        out.loops = order;
        Ok(out)
    }
}

/// The class rule `adm` a readout consults for a non-zero constant channel, bound to the data `lau` it reads (the
/// public [`crate::constants::ClassAdmission`] is detachable from the data): its scheme the data's form (direct iff
/// stamped direct), for direct data its ghost number the certificate's (`not_requested` 0; `complete`,
/// `zero_convergent_root`, `incomplete` 1), and its order the data's units (`lau.loops`, after [`Laurent::in_order`]).
/// A caller supplying class information stays responsible for the true class of tagged data.
fn bound_admission(lau: &Laurent, adm: &crate::constants::ClassAdmission) -> Result<(), String> {
    use crate::constants::{Ghost, Scheme};
    use crate::direct::DirectCertificate;
    let scheme = if lau.form.is_direct() { Scheme::Direct } else { Scheme::Tagged };
    if adm.scheme != scheme {
        return Err(format!(
            "DetachedAdmission: the class rule's method {:?} is not the data's {scheme:?} (refused)",
            adm.scheme
        ));
    }
    if let DataForm::Direct { constant, .. } = lau.form {
        let ghost = match constant {
            DirectCertificate::NotRequested => Ghost::Zero,
            DirectCertificate::Complete | DirectCertificate::ZeroConvergentRoot | DirectCertificate::Incomplete => {
                Ghost::One
            }
            DirectCertificate::Partial => {
                return Err("DetachedAdmission: a partial certificate names no ghost number (refused)".into());
            }
        };
        if adm.ghost != ghost {
            return Err(format!(
                "DetachedAdmission: the class rule's ghost number {:?} is not the certificate's {ghost:?} ({}) (refused)",
                adm.ghost,
                constant.label()
            ));
        }
    }
    if adm.order != lau.loops {
        return Err(format!(
            "DetachedAdmission: the class rule's order {} is not the data's order {} (refused)",
            adm.order, lau.loops
        ));
    }
    Ok(())
}

/// THE class rule ([`crate::constants::ClassAdmission`]) of data `lau` of order `order` of a class of ghost number `n`,
/// the scheme the data's form (a direct stamp, else tagged). A class whose ghost number is neither 0 nor 1 has no row
/// in THE tables: data carrying a non-zero constant channel are refused by name; other data are read under the rule of
/// ghost number 0 (no constant channel is consulted).
///
/// # Errors
///
/// [`ReadoutError::Invalid`] for order 0; [`ReadoutError::NonLocal`] for a constant channel of a class of another
/// ghost number.
pub fn class_admission(
    lau: &Laurent,
    order: u32,
    n: i64,
) -> Result<crate::constants::ClassAdmission, ReadoutError> {
    if order == 0 {
        return Err(ReadoutError::Invalid(format!("order {order}: readouts exist from order 1")));
    }
    let scheme = match lau.form() {
        DataForm::Tagged => crate::constants::Scheme::Tagged,
        DataForm::Direct { .. } => crate::constants::Scheme::Direct,
    };
    let ghost = match u64::try_from(n).ok().and_then(crate::constants::Ghost::of_number) {
        Some(g) => g,
        None => {
            for (name, per) in lau.channels() {
                if name == RATIONAL {
                    continue;
                }
                if let Some((key, _)) = per.iter().find(|(_, v)| v.iter().any(|x| *x != 0)) {
                    return Err(ReadoutError::NonLocal {
                        readout: format!("class data of ghost number {n}"),
                        monomial: name.to_owned(),
                        key: *key,
                        allowed: Vec::new(),
                    });
                }
            }
            crate::constants::Ghost::Zero
        }
    };
    Ok(crate::constants::ClassAdmission { order, scheme, ghost })
}

/// The declared constants `adm` admits at `key` (for a refusal's text).
fn admitted_at(adm: &crate::constants::ClassAdmission, key: Key) -> Vec<String> {
    crate::constants::DECLARED
        .iter()
        .filter(|d| adm.admits(d.name, key.0, key.1).unwrap_or(false))
        .map(|d| d.name.to_owned())
        .collect()
}

/// The kind of a readout.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Kind {
    /// `K` at `eps^-j`.
    Pole(i32),
    /// `sum_{r = k >= 1} c[r, k]`.
    Finite,
    /// One key `c[r, k]`.
    Key(i32, i32),
    /// `sum_{r - k = n} c[r, k]`.
    EtaEps(i32),
    /// Direct data: the projected constant `c[0, 0]` under the certificate `complete`.
    Constant,
}

/// A quantity read from class sums (module documentation), on a channel
/// (default the rational part).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Readout {
    /// What is read.
    pub kind: Kind,
    /// The channel: [`RATIONAL`] or a transcendental monomial.
    pub monomial: String,
}

/// The pole of order one; at `l = 1` exactly `c[0, 1] = N0`.
pub const POLE: Kind = Kind::Pole(1);
/// The finite read-off of bookkeeping B; at `l = 1` exactly `c[1, 1] = N1`.
pub const BREAKING: Kind = Kind::Finite;

impl Readout {
    fn of_kind(kind: Kind) -> Readout {
        Readout {
            kind,
            monomial: RATIONAL.to_owned(),
        }
    }

    /// `K` at `eps^-j`: `sum_{k - r = j} c[r, k]`.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] for `j < 1`.
    pub fn pole(j: i32) -> Result<Readout, ReadoutError> {
        if j < 1 {
            return Err(ReadoutError::Invalid("pole(j) needs j >= 1".into()));
        }
        Ok(Self::of_kind(Kind::Pole(j)))
    }

    /// The finite read-off of bookkeeping B: `sum_{r = k >= 1} c[r, k]`.
    pub fn finite() -> Readout {
        Self::of_kind(Kind::Finite)
    }

    /// The key `c[r, k]`.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] for `r < 0`.
    pub fn kf(r: i32, k: i32) -> Result<Readout, ReadoutError> {
        if r < 0 {
            return Err(ReadoutError::Invalid("kf(r, k) needs r >= 0".into()));
        }
        Ok(Self::of_kind(Kind::Key(r, k)))
    }

    /// The coefficient of `eps^n` at `eta = eps`.
    pub fn at_eta_eps(n: i32) -> Readout {
        Self::of_kind(Kind::EtaEps(n))
    }

    /// Direct data: the projected constant `c[0, 0]`, read only from data certified `complete` (a missing key is
    /// then zero); refused on tagged data and on direct data without the certificate.
    pub fn constant() -> Readout {
        Self::of_kind(Kind::Constant)
    }

    /// The readout of the fit key `(r, k)` on data of form `form`: on direct data the key `(0, 0)` is
    /// [`Readout::constant`]; every other key (and every key of tagged data) is [`Readout::kf`].
    ///
    /// # Errors
    ///
    /// As [`Readout::kf`].
    pub fn of_key(form: DataForm, r: i32, k: i32) -> Result<Readout, ReadoutError> {
        if form.is_direct() && (r, k) == (0, 0) {
            return Ok(Self::constant());
        }
        Self::kf(r, k)
    }

    /// Refuses this readout on data of form `form` ([`crate::direct`]): on direct data only `pole(j)`, `kf(0, k >= 1)`
    /// and `constant()` (the latter under the certificate `complete`); on tagged data every readout but
    /// `constant()`.
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Form`] with the refusal's name: `TaggedReadoutOnDirectData`, `DirectReadoutOnTaggedData`,
    /// `ConstantNotCertified`.
    pub fn admit_form(&self, form: DataForm) -> Result<(), ReadoutError> {
        // the pole range in THE shared admission, before any data path (the parametric route returned on empty
        // data after admit_form alone); `kind` is a public field
        if let Kind::Pole(j) = self.kind
            && j < 1
        {
            return Err(ReadoutError::Invalid(format!("pole({j}) needs j >= 1 (refused at admission)")));
        }
        if let Kind::Key(r, k) = self.kind
            && r < 0
        {
            return Err(ReadoutError::Invalid(format!("kf({r}, {k}) needs r >= 0 (refused at admission)")));
        }
        match (form, self.kind) {
            (DataForm::Tagged, Kind::Constant) => Err(ReadoutError::Form(format!(
                "DirectReadoutOnTaggedData: {self} is a readout of the direct form ({}); the data are tagged (refused)",
                crate::direct::DIRECT_KEY_FORM
            ))),
            (DataForm::Tagged, _) => Ok(()),
            (DataForm::Direct { .. }, Kind::Pole(_)) => Ok(()),
            (DataForm::Direct { .. }, Kind::Key(0, k)) if k >= 1 => Ok(()),
            (d @ DataForm::Direct { .. }, Kind::Constant) => {
                if d.constant_complete() {
                    Ok(())
                } else {
                    Err(ReadoutError::Form(format!(
                        "ConstantNotCertified: {self} on {} data: a constant is read only under the certificate {:?} (refused)",
                        d.describe(),
                        crate::direct::COMPLETE
                    )))
                }
            }
            (d @ DataForm::Direct { .. }, _) => Err(ReadoutError::Form(format!(
                "TaggedReadoutOnDirectData: {self} is a readout of the tagged form; the data are {} (refused)",
                d.describe()
            ))),
        }
    }

    /// A named quantity of the class-data providers: `"pole"` ([`POLE`]) or
    /// `"breaking"` ([`BREAKING`]).
    ///
    /// # Errors
    ///
    /// [`ReadoutError::Invalid`] for any other name.
    pub fn named(quantity: &str) -> Result<Readout, ReadoutError> {
        match quantity {
            "pole" => Ok(Self::of_kind(POLE)),
            "breaking" => Ok(Self::of_kind(BREAKING)),
            other => Err(ReadoutError::Invalid(format!("unknown quantity {other:?}"))),
        }
    }

    /// The same readout on another channel.
    pub fn on(&self, monomial: &str) -> Readout {
        Readout {
            kind: self.kind,
            monomial: monomial.to_owned(),
        }
    }

    /// The keys among `available` that this readout sums.
    pub fn keys<'a>(&self, available: impl IntoIterator<Item = &'a Key>) -> Vec<Key> {
        let mut out: Vec<Key> = available
            .into_iter()
            .copied()
            .filter(|&(r, k)| match self.kind {
                Kind::Pole(j) => k - r == j,
                Kind::Finite => r == k && k >= 1,
                Kind::Key(rr, kk) => r == rr && k == kk,
                Kind::EtaEps(n) => r - k == n,
                Kind::Constant => r == 0 && k == 0,
            })
            .collect();
        out.sort_unstable();
        out
    }

    /// True for the readouts that need complete finite parts:
    /// `at_eta_eps(n >= 0)` and `kf(r, k <= 0)`.
    pub fn needs_exact(&self) -> bool {
        matches!(self.kind, Kind::EtaEps(n) if n >= 0)
            || matches!(self.kind, Kind::Key(_, k) if k <= 0)
    }

    /// `{"1": rational part, t: part of each admitted monomial t}` of the
    /// readout on `lau` (a monomial that is zero on the readout's keys is
    /// omitted).
    ///
    /// # Errors
    ///
    /// [`ReadoutError::NonLocal`] if a monomial is non-zero at a key of the
    /// readout where `adm` does not admit it (checked per key BEFORE the sum);
    /// [`ReadoutError::NotStated`] at order 4 and above for a constant channel;
    /// [`ReadoutError::Bookkeeping`] if the readout needs exact data and `lau`
    /// is not exact.
    pub fn apply(
        &self,
        lau: &Laurent,
        adm: &crate::constants::ClassAdmission,
    ) -> Result<BTreeMap<String, Vec<u64>>, ReadoutError> {
        // the pole range is part of admit_form
        self.admit_form(lau.form)?;
        // direct data are read only if every non-zero key is one their stamp admits: a key r != 0, a pole beyond
        // the units' loops, a constant without its certificate, any key of a convergent root
        lau.admit_stamp()
            .map_err(|e| ReadoutError::Form(format!("{e} (read by {self})")))?;
        if self.needs_exact() && !lau.exact {
            return Err(ReadoutError::Bookkeeping(self.to_string()));
        }
        let f = &lau.field;
        // A class rule consulted for a constant is bound to the data it reads
        let bound = bound_admission(lau, adm);
        let mut out = BTreeMap::new();
        for (name, per) in lau.channels() {
            let mut total = vec![0u64; lau.n];
            for rk in self.keys(per.keys()) {
                let values = &per[&rk];
                if name != RATIONAL && values.iter().any(|x| *x != 0) {
                    bound.clone().map_err(|e| ReadoutError::Invalid(format!("{e} (read by {self})")))?;
                }
                // every non-zero constant channel admitted at ITS key before it is added (a cancellation across
                // keys can no longer hide a non-admitted key)
                if name != RATIONAL
                    && values.iter().any(|x| *x != 0)
                    && !adm.admits(name, rk.0, rk.1).map_err(|e| match e {
                        crate::constants::ConstantError::NotStated(o) => ReadoutError::NotStated(o),
                        e => ReadoutError::Invalid(e.to_string()),
                    })?
                {
                    return Err(ReadoutError::NonLocal {
                        readout: self.to_string(),
                        monomial: name.to_owned(),
                        key: rk,
                        allowed: admitted_at(adm, rk),
                    });
                }
                for (a, b) in total.iter_mut().zip(values) {
                    *a = f.add(*a, *b);
                }
            }
            if name == RATIONAL || total.iter().any(|x| *x != 0) {
                out.insert(name.to_owned(), total);
            }
        }
        Ok(out)
    }

    /// The channel [`Readout::monomial`] of [`Readout::apply`] (zeros if it vanishes).
    ///
    /// # Errors
    ///
    /// As [`Readout::apply`].
    pub fn value(
        &self,
        lau: &Laurent,
        adm: &crate::constants::ClassAdmission,
    ) -> Result<Vec<u64>, ReadoutError> {
        Ok(self
            .apply(lau, adm)?
            .remove(&self.monomial)
            .unwrap_or_else(|| vec![0; lau.n]))
    }
}

impl std::fmt::Display for Readout {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        let what = match self.kind {
            Kind::Pole(j) => format!("pole({j})"),
            Kind::Finite => "finite()".to_owned(),
            Kind::Key(r, k) => format!("kf({r}, {k})"),
            Kind::EtaEps(n) => format!("at_eta_eps({n})"),
            Kind::Constant => "constant()".to_owned(),
        };
        if self.monomial == RATIONAL {
            f.write_str(&what)
        } else {
            write!(f, "{what}[{}]", self.monomial)
        }
    }
}

#[cfg(test)]
mod explicit_zero {
    use super::*;
    use crate::direct::{DirectCertificate, DirectOptionLabel};

    fn direct(constant: DirectCertificate) -> DataForm {
        DataForm::Direct { option: DirectOptionLabel::A, constant, space: None }
    }

    fn lau(form: DataForm, keys: &[((i32, i32), u64)]) -> Result<Laurent, ReadoutError> {
        let c: Channel = keys.iter().map(|(k, v)| (*k, vec![*v])).collect();
        Laurent::new_stamped(2, PrimeField::standard(), 1, c, false, form)
    }

    /// An explicit zero is refused at construction by the same key rule as a non-zero value, beside the allowed absent
    /// key. A zero that reduces from the prime is an explicit zero too.
    #[test]
    fn an_explicit_zero_key_is_refused_beside_the_allowed_absent_key() {
        // order 2: no constant is admitted anywhere
        let none = crate::constants::ClassAdmission {
            order: 2,
            scheme: crate::constants::Scheme::Direct,
            ghost: crate::constants::Ghost::One,
        };
        let p = PrimeField::standard().p();
        let nr = direct(DirectCertificate::NotRequested);
        // the counterexample: `(0, 0) -> [0]` under not_requested, as 0 and as p (reduced to 0)
        for v in [0, p] {
            let e = lau(nr, &[((0, 0), v), ((0, 1), 3)]).unwrap_err().to_string();
            assert!(e.starts_with("ConstantWithoutCertificate"), "{v}: {e}");
            assert!(e.contains("explicit zero included"), "{v}: {e}");
        }
        // beside it, the allowed ABSENT key: built, no `(0, 0)` slot exposed, the constant not readable
        let ok = lau(nr, &[((0, 1), 3)]).unwrap();
        let channels = ok.admitted_channels().unwrap();
        assert!(channels.iter().all(|(_, c)| !c.contains_key(&(0, 0))), "{channels:?}");
        assert!(Readout::constant().value(&ok, &none).is_err());
        // a convergent root: an explicit zero is a key; with no key it reads its zero constant
        let zcr = direct(DirectCertificate::ZeroConvergentRoot);
        let e = lau(zcr, &[((0, 0), 0)]).unwrap_err().to_string();
        assert!(e.starts_with("ZeroConvergentRootWithKey"), "{e}");
        assert_eq!(Readout::constant().value(&lau(zcr, &[]).unwrap(), &none).unwrap(), vec![0]);
        // the other key rules, each with a zero value
        let complete = direct(DirectCertificate::Complete);
        for (key, name) in [
            ((1, 0), "InvalidDirectKey"),
            ((0, -1), "PositivePower"),
            ((0, 3), "PoleOutsideWindow"),
        ] {
            let e = lau(complete, &[(key, 0), ((0, 1), 3)]).unwrap_err().to_string();
            assert!(e.starts_with(name), "{key:?}: {e}");
        }
        // an allowed key may hold an explicit zero: the constant under its certificate, a pole inside the window
        let z = lau(complete, &[((0, 0), 0), ((0, 2), 0), ((0, 1), 3)]).unwrap();
        assert_eq!(Readout::constant().value(&z, &none).unwrap(), vec![0]);
        assert_eq!(Readout::pole(1).unwrap().value(&z, &none).unwrap(), vec![3]);
        // tagged data: nothing to check
        lau(DataForm::Tagged, &[((1, 0), 0), ((0, 0), 0)]).unwrap();
    }
}

#[cfg(test)]
mod restamp {
    use super::*;
    use crate::direct::{DirectCertificate, DirectOptionLabel};

    /// Inside the crate too, data stamped direct are never restamped (another certificate, another option, back to
    /// tagged); the same stamp again is accepted. (Outside the crate there is no restamp at all: `with_form` is
    /// crate-private.)
    #[test]
    fn data_stamped_direct_are_not_restamped() {
        let a_poles = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::NotRequested, space: None };
        let nr = Laurent::new_stamped(1, PrimeField::standard(), 1, BTreeMap::new(), false, a_poles).unwrap();
        for other in [
            DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::Complete, space: None },
            DataForm::Direct { option: DirectOptionLabel::C, constant: DirectCertificate::NotRequested, space: None },
            DataForm::Tagged,
        ] {
            let e = nr.clone().with_form(other).unwrap_err().to_string();
            assert!(e.contains("Restamp"), "{other:?}: {e}");
        }
        nr.with_form(a_poles).unwrap();
    }
}

/// A readout admits a constant key by key BEFORE the keys are summed.
#[cfg(test)]
mod n5_per_key {
    use super::*;
    use crate::constants::{ClassAdmission, Ghost, Scheme};
    use crate::direct::{DirectCertificate, DirectOptionLabel};

    fn one(keys: &[((i32, i32), u64)]) -> Channel {
        keys.iter().map(|(k, v)| (*k, vec![*v])).collect()
    }

    fn with_zeta3(rational: &[((i32, i32), u64)], zeta3: &[((i32, i32), u64)]) -> Laurent {
        let t = BTreeMap::from([("zeta3".to_owned(), one(zeta3))]);
        Laurent::with_transcendental(3, PrimeField::standard(), 1, one(rational), t, false).unwrap()
    }

    /// (a) Tagged, ghost 0, order 3: `+zeta3 X` at `(1, 2)` (not admitted) and `-zeta3 X` at `(0, 1)` (admitted) both
    /// feed `pole(1)` (`k - r = 1`); the `zeta3` total is ZERO, and the readout refuses naming `(1, 2)`. (b) Direct,
    /// ghost 1, order 3: `zeta3 X` at `(0, 1)`, a non-zero total: refused naming `(0, 1)`; at the ghost-one constant
    /// `(0, 0)` it is read by `constant()`.
    #[test]
    fn a_constant_is_admitted_key_by_key_before_the_sum() {
        let f = PrimeField::standard();
        let x = 5u64;
        let tagged0 = ClassAdmission { order: 3, scheme: Scheme::Tagged, ghost: Ghost::Zero };
        let a = with_zeta3(&[((0, 1), 1)], &[((1, 2), x), ((0, 1), f.neg(x))]);
        let e = Readout::pole(1).unwrap().apply(&a, &tagged0).unwrap_err();
        assert!(
            matches!(&e, ReadoutError::NonLocal { monomial, key, .. } if monomial == "zeta3" && *key == (1, 2)),
            "{e}"
        );
        // control: the admitted key alone is read, in the channel zeta3
        let ok = with_zeta3(&[((0, 1), 1)], &[((0, 1), x)]);
        assert_eq!(Readout::pole(1).unwrap().on("zeta3").value(&ok, &tagged0).unwrap(), vec![x]);
        // (b)
        let complete = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::Complete, space: None };
        let direct1 = ClassAdmission { order: 3, scheme: Scheme::Direct, ghost: Ghost::One };
        let b = with_zeta3(&[((0, 0), 1), ((0, 1), 1)], &[((0, 1), x)]).with_form(complete).unwrap();
        let e = Readout::pole(1).unwrap().apply(&b, &direct1).unwrap_err();
        assert!(
            matches!(&e, ReadoutError::NonLocal { monomial, key, .. } if monomial == "zeta3" && *key == (0, 1)),
            "{e}"
        );
        let c = with_zeta3(&[((0, 0), 1), ((0, 1), 1)], &[((0, 0), x)]).with_form(complete).unwrap();
        assert_eq!(Readout::constant().on("zeta3").value(&c, &direct1).unwrap(), vec![x]);
    }

    /// A readout consulting the class rule for a constant channel refuses a rule cross-wired to the data (scheme
    /// against the form, ghost number against the direct certificate, order against the data's units). N5's data:
    /// in an earlier version `tagged0` on the direct ghost-one data `b` selected the tagged ghost-zero row and
    /// read the direct simple pole's `zeta(3)`.
    #[test]
    fn a_cross_wired_class_rule_is_refused() {
        let x = 5u64;
        let rule = |order: u32, scheme: Scheme, ghost: Ghost| ClassAdmission { order, scheme, ghost };
        let complete = DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::Complete, space: None };
        let not_requested =
            DataForm::Direct { option: DirectOptionLabel::A, constant: DirectCertificate::NotRequested, space: None };
        let tagged = with_zeta3(&[((0, 1), 1)], &[((0, 1), x)]);
        let direct_one = with_zeta3(&[((0, 0), 1), ((0, 1), 1)], &[((0, 1), x)]).with_form(complete).unwrap();
        let direct_zero = with_zeta3(&[((0, 1), 1)], &[((0, 1), x)]).with_form(not_requested).unwrap();
        // (case, data, rule; Some: the refusal's words; None: read [x])
        let cases: [(&str, &Laurent, ClassAdmission, Option<&str>); 7] = [
            ("direct ghost-one data, the tagged ghost-zero rule", &direct_one, rule(3, Scheme::Tagged, Ghost::Zero), Some("method")),
            ("direct ghost-one data, a direct ghost-zero rule", &direct_one, rule(3, Scheme::Direct, Ghost::Zero), Some("ghost number")),
            ("direct ghost-zero data, a direct ghost-one rule", &direct_zero, rule(3, Scheme::Direct, Ghost::One), Some("ghost number")),
            ("tagged data, a direct rule", &tagged, rule(3, Scheme::Direct, Ghost::Zero), Some("method")),
            ("tagged data of order 3, a rule of order 2", &tagged, rule(2, Scheme::Tagged, Ghost::Zero), Some("order")),
            ("tagged data, its own rule", &tagged, rule(3, Scheme::Tagged, Ghost::Zero), None),
            ("direct ghost-zero data, its own rule", &direct_zero, rule(3, Scheme::Direct, Ghost::Zero), None),
        ];
        for (case, data, adm, want) in cases {
            let got = Readout::pole(1).unwrap().on("zeta3").value(data, &adm);
            match want {
                None => assert_eq!(got.unwrap_or_else(|e| panic!("{case}: {e}")), vec![x], "{case}"),
                Some(w) => {
                    let e = got.expect_err(case).to_string();
                    assert!(e.contains("DetachedAdmission") && e.contains(w), "{case}: {e}");
                }
            }
        }
    }
}
