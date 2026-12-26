//! THE Levi-Civita convention of everything this package writes: `epsilon^{0123} = +1`, with `gamma5 = i gamma^0
//! gamma^1 gamma^2 gamma^3` and the metric `diag(+1, -1, -1, -1)`, so that `tr[gamma^mu gamma^nu gamma^rho gamma^sigma
//! gamma5] = -4 i epsilon^{mu nu rho sigma}`.
//!
//! Two other normalisations of the tensor meet the code. Each is converted by ONE function of this module, which
//! every site calls; no other literal of either factor is left in the production sources (the test
//! `levi_civita_sites` of `feynkit-renorm` scans them):
//!
//! * [`idenso_factor`]: the algebra library's tensor (`idenso::epsilon::EPSILON_SYMBOL`, normalised by
//!   `tr[...] = 4 epsilon`, i.e. `epsilon^{0123} = -i`) is `idenso_factor() * epsilon`;
//! * [`file_sign`]: the model file's (UFO, ALOHA) `Epsilon` (`epsilon_{0123} = +1`, i.e. `epsilon^{0123} = -1`) is
//!   `file_sign() * epsilon`; as `file_sign()^2 = 1`, also `epsilon = file_sign() * Epsilon`.
//!
//! The sites (each calls the function, never a literal): the engine's writer of the records'
//! `levi_civita` (`gammalooprs::uv::blocks::convert_idenso_levi_civita`: [`idenso_factor`]); the generator's lowering
//! of a model file's `Epsilon` into the algebra library's tensor (`feynkit-generator`: [`file_sign`] over
//! [`idenso_factor`]); the port's model writer (`feynkit-renorm` `writer`), the minimiser
//! (`rules_min::lorentz::FILE_EPSILON_SIGN`, the explicit matrices), and the two value readers of a model file
//! (`dirac_basis::lorentz`, `model_values`): [`file_sign`]. This crate is the lowest one that every site's crate
//! (`feynkit-generator`, `feynkit-renorm`, `gammalooprs`) already depends on directly: no new dependency.

use symbolica::atom::Atom;

/// The algebra library's Levi-Civita tensor in the convention: `epsilon_idenso = idenso_factor() * epsilon`
/// (Idenso normalises `epsilon^{0123} = -i`).
#[must_use]
pub fn idenso_factor() -> Atom {
    -Atom::i()
}

/// The model file's Levi-Civita tensor in the convention: `Epsilon = file_sign() * epsilon` (UFO:
/// `epsilon_{0123} = +1`, so `epsilon^{0123} = -1`); its square is `1`.
#[must_use]
pub const fn file_sign() -> i64 {
    -1
}
