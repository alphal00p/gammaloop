//! The Laurent coefficients of the unit-mass one-loop tadpole
//! `T(ε) = exp(γ_E ε)·Γ(1+ε)/(ε(1-ε))` (the vacuum master
//! `-Gam(1,1)/(ep*(ep-1))` of the data) and of `T²`, `T³`, computed
//! independently of Vakint with sympy's own Gamma series:
//!
//! ```text
//! e = sympy.symbols('e')
//! T = sympy.exp(sympy.EulerGamma*e)*sympy.gamma(1+e)/(e*(1-e))
//! s = sympy.expand(sympy.series(T**n, e, 0, last+1).removeO())
//! sympy.expand(sympy.simplify(sympy.nsimplify(sympy.simplify(s.coeff(e, k))).rewrite(sympy.zeta)))
//! ```
//!
//! for `n = 1, 2, 3` and `last = 7, 5, 4`, printed verbatim below as
//! `(k, coefficient of ε^k)`. Shared by the master unit tests and the
//! public-API truncation guard tests.

pub const TADPOLE: &[(i64, &str)] = &[
    (-1, "1"),
    (0, "1"),
    (1, "pi**2/12 + 1"),
    (2, "-zeta(3)/3 + pi**2/12 + 1"),
    (3, "-zeta(3)/3 + pi**4/160 + pi**2/12 + 1"),
    (
        4,
        "-zeta(3)/3 - pi**2*zeta(3)/36 - zeta(5)/5 + pi**4/160 + pi**2/12 + 1",
    ),
    (
        5,
        "-zeta(3)/3 - pi**2*zeta(3)/36 - zeta(5)/5 + zeta(3)**2/18 + 61*pi**6/120960 + pi**4/160 + pi**2/12 + 1",
    ),
    (
        6,
        "-zeta(3)/3 - pi**2*zeta(3)/36 - pi**4*zeta(3)/480 - zeta(5)/5 - pi**2*zeta(5)/60 - zeta(7)/7 + zeta(3)**2/18 + 61*pi**6/120960 + pi**4/160 + pi**2/12 + 1",
    ),
    (
        7,
        "-zeta(3)/3 - pi**2*zeta(3)/36 - pi**4*zeta(3)/480 - zeta(5)/5 - pi**2*zeta(5)/60 - zeta(7)/7 + pi**2*zeta(3)**2/216 + zeta(3)**2/18 + zeta(3)*zeta(5)/15 + 1261*pi**8/29030400 + 61*pi**6/120960 + pi**4/160 + pi**2/12 + 1",
    ),
];

pub const TADPOLE_SQUARED: &[(i64, &str)] = &[
    (-2, "1"),
    (-1, "2"),
    (0, "pi**2/6 + 3"),
    (1, "-2*zeta(3)/3 + pi**2/3 + 4"),
    (2, "-4*zeta(3)/3 + 7*pi**4/360 + pi**2/2 + 5"),
    (
        3,
        "-2*zeta(3) - pi**2*zeta(3)/9 - 2*zeta(5)/5 + 7*pi**4/180 + 6 + 2*pi**2/3",
    ),
    (
        4,
        "-8*zeta(3)/3 - 2*pi**2*zeta(3)/9 - 4*zeta(5)/5 + 2*zeta(3)**2/9 + 31*pi**6/15120 + 7*pi**4/120 + 7 + 5*pi**2/6",
    ),
    (
        5,
        "-10*zeta(3)/3 - pi**2*zeta(3)/3 - 7*pi**4*zeta(3)/540 - 6*zeta(5)/5 - pi**2*zeta(5)/15 - 2*zeta(7)/7 + 4*zeta(3)**2/9 + 31*pi**6/7560 + 7*pi**4/90 + 8 + pi**2",
    ),
];

pub const TADPOLE_CUBED: &[(i64, &str)] = &[
    (-3, "1"),
    (-2, "3"),
    (-1, "pi**2/4 + 6"),
    (0, "-zeta(3) + 3*pi**2/4 + 10"),
    (1, "-3*zeta(3) + 19*pi**4/480 + 3*pi**2/2 + 15"),
    (
        2,
        "-6*zeta(3) - pi**2*zeta(3)/4 - 3*zeta(5)/5 + 19*pi**4/160 + 21 + 5*pi**2/2",
    ),
    (
        3,
        "-10*zeta(3) - 3*pi**2*zeta(3)/4 - 9*zeta(5)/5 + zeta(3)**2/2 + 631*pi**6/120960 + 19*pi**4/80 + 28 + 15*pi**2/4",
    ),
    (
        4,
        "-15*zeta(3) - 3*pi**2*zeta(3)/2 - 19*pi**4*zeta(3)/480 - 18*zeta(5)/5 - 3*pi**2*zeta(5)/20 - 3*zeta(7)/7 + 3*zeta(3)**2/2 + 631*pi**6/40320 + 36 + 19*pi**4/48 + 21*pi**2/4",
    ),
];
