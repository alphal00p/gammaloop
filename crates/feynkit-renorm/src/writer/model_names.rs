//! The names of the renormalisation parameters of the model file: the ONE place
//! where the naming scheme lives (it may still change, so every name the writer
//! prints comes from these functions).
//!
//! A parameter is `<object><l>__<element>__<piece>__<monomial>`:
//!
//! * `<object>`: `deltaS` (singular counterterm, `eps^-j`), `DeltaS` (finite
//!   restoring counterterm), `Estar` and `hatDeltaStar` (the B* remainders,
//!   insertion only), `Sq` (bookkeeping A);
//! * `<l>`: the loop order;
//! * `<element>`: the all-order basis element ([`crate::bases::AllOrderElement`]
//!   name, a sterile leg `~s` written `_s`);
//! * `<piece>`: `pole<j>` (`1/eps^j`), `fin` (the finite part of the action),
//!   `eta<n>` (`eta^n` of a remainder), and for any other key `eta<r>pole<j>` /
//!   `eta<r>eps<e>`;
//! * `<monomial>`: the monomial of input couplings, factors in the order of
//!   [`MONOMIAL_ORDER`] written by their abbreviation and power (`gp2_yu2`).
//!
//! The parameter without `__<monomial>` is the sum over its monomials; the
//! parameter with a coupling-order class instead of a monomial
//! (`..__GB2YUK2`) is the sum over the monomials of that class (it is what a
//! coupling uses when the class holds several monomials).

/// The input couplings in the order of a monomial, with their abbreviation.
pub const MONOMIAL_ORDER: [(&str, &str); 8] = [
    ("g_s", "gs"),
    ("g", "g"),
    ("gp", "gp"),
    ("y_u", "yu"),
    ("y_d", "yd"),
    ("y_e", "ye"),
    ("lambda", "lam"),
    ("m2", "msq"),
];

/// The object of an entry of the parameter form (`C`, `E`, `hD`, `Sq`) at a key
/// `(r, e)`: `deltaS` / `DeltaS` split by the power of `eps`.
pub fn object(code: &str, key: (u32, i32)) -> String {
    match code {
        "C" if key.1 < 0 => "deltaS".into(),
        "C" => "DeltaS".into(),
        "E" => "Estar".into(),
        "hD" => "hatDeltaStar".into(),
        other => other.to_owned(),
    }
}

/// The piece of a key `(r, e)` of an object.
pub fn piece(code: &str, key: (u32, i32)) -> String {
    let (r, e) = key;
    match (code, r, e) {
        ("C" | "Sq", 0, e) if e < 0 => format!("pole{}", -e),
        ("C" | "Sq", 0, 0) => "fin".into(),
        ("E" | "hD", n, 0) => format!("eta{n}"),
        (_, 0, e) if e < 0 => format!("pole{}", -e),
        (_, r, e) if e < 0 => format!("eta{r}pole{}", -e),
        (_, r, e) => format!("eta{r}eps{e}"),
    }
}

/// The element part of a name.
pub fn element(alpha: &str) -> String {
    alpha.replace("~s", "_s")
}

/// The monomial token of `exponents` (input coupling -> power); `one` for the
/// empty monomial. An input coupling outside [`MONOMIAL_ORDER`] is written by
/// its own name (with `__` refused by the caller).
pub fn monomial(exponents: &[(String, i64)]) -> String {
    let mut out: Vec<String> = Vec::new();
    for (name, abbr) in MONOMIAL_ORDER {
        if let Some((_, p)) = exponents.iter().find(|(n, _)| n == name)
            && *p != 0
        {
            out.push(format!("{abbr}{p}"));
        }
    }
    for (n, p) in exponents {
        if *p != 0 && !MONOMIAL_ORDER.iter().any(|(m, _)| m == n) {
            out.push(format!("{}{p}", n.replace('_', "")));
        }
    }
    if out.is_empty() {
        "one".into()
    } else {
        out.join("_")
    }
}

/// The monomial as a formula (`gp^2*y_u^2`).
pub fn monomial_text(exponents: &[(String, i64)]) -> String {
    let mut out: Vec<String> = Vec::new();
    for (name, _) in MONOMIAL_ORDER {
        if let Some((_, p)) = exponents.iter().find(|(n, _)| n == name)
            && *p != 0
        {
            out.push(if *p == 1 {
                name.to_owned()
            } else {
                format!("{name}^{p}")
            });
        }
    }
    for (n, p) in exponents {
        if *p != 0 && !MONOMIAL_ORDER.iter().any(|(m, _)| m == n) {
            out.push(format!("{n}^{p}"));
        }
    }
    if out.is_empty() {
        "1".into()
    } else {
        out.join("*")
    }
}

/// The coupling-order class token (`GB2YUK2`).
pub fn class(kappa: &[(String, i64)]) -> String {
    let t: String = kappa.iter().map(|(o, p)| format!("{o}{p}")).collect();
    if t.is_empty() { "K0".into() } else { t }
}

/// The parameter of one monomial.
pub fn parameter(code: &str, order: u32, alpha: &str, key: (u32, i32), mono: &str) -> String {
    format!(
        "{}{order}__{}__{}__{mono}",
        object(code, key),
        element(alpha),
        piece(code, key)
    )
}

/// The parameter of the sum over the monomials.
pub fn sum_parameter(code: &str, order: u32, alpha: &str, key: (u32, i32)) -> String {
    format!(
        "{}{order}__{}__{}",
        object(code, key),
        element(alpha),
        piece(code, key)
    )
}

/// The parameter of the sum over the monomials of one coupling-order class.
pub fn class_parameter(
    code: &str,
    order: u32,
    alpha: &str,
    key: (u32, i32),
    kappa: &[(String, i64)],
) -> String {
    format!(
        "{}{order}__{}__{}__{}",
        object(code, key),
        element(alpha),
        piece(code, key),
        class(kappa)
    )
}

/// The read-off constant of a basis element with a tree coefficient.
pub fn readoff(order: u32, alpha: &str, key: (u32, i32)) -> String {
    format!("dZ{order}__{}__{}", element(alpha), piece("C", key))
}

/// The label every read-off constant carries.
pub const READOFF_LABEL: &str =
    "read off from the symmetric four-dimensional part of the simple pole";

/// One line for a reader of the parameter list.
pub fn meaning(
    code: &str,
    order: u32,
    alpha_meaning: &str,
    key: (u32, i32),
    mono_text: Option<&str>,
) -> String {
    let what = match (code, key) {
        ("C", (0, e)) if e < 0 => format!("{order}-loop pole 1/eps^{} of", -e),
        ("C", _) => format!("{order}-loop finite restoring counterterm of"),
        ("E", (n, _)) => format!("{order}-loop remainder E* (eta^{n}, insertion only) of"),
        ("hD", (n, _)) => format!("{order}-loop remainder hatDelta* (eta^{n}, insertion only) of"),
        (_, (r, e)) => format!("{order}-loop {code} at eta^{r} eps^{e} of"),
    };
    match mono_text {
        Some(m) => format!("{what} {alpha_meaning}, order {m}"),
        None => format!("{what} {alpha_meaning}, all orders summed"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_read_back_and_do_not_collide() {
        let m = monomial(&[("y_u".into(), 2), ("gp".into(), 2)]);
        assert_eq!(m, "gp2_yu2");
        assert_eq!(
            parameter("C", 2, "B_B_b2", (0, -1), &m),
            "deltaS2__B_B_b2__pole1__gp2_yu2"
        );
        assert_eq!(
            sum_parameter("C", 1, "B_B_b3", (0, 0)),
            "DeltaS1__B_B_b3__fin"
        );
        assert_eq!(
            parameter("hD", 1, "B_gh_B_e1", (0, 0), "gp2"),
            "hatDeltaStar1__B_gh_B_e1__eta0__gp2"
        );
        assert_eq!(element("gh_B_U~s_Ubar"), "gh_B_U_s_Ubar");
        assert_eq!(monomial(&[]), "one");
        assert_eq!(
            monomial(&[("lambda".into(), 1), ("m2".into(), 1)]),
            "lam1_msq1"
        );
        assert_eq!(
            monomial_text(&[("gp".into(), 2), ("y_u".into(), 2)]),
            "gp^2*y_u^2"
        );
        // every token: letters then digits, so two monomials never print alike
        let a = monomial(&[("g".into(), 1), ("gp".into(), 2)]);
        let b = monomial(&[("g".into(), 12)]);
        assert_ne!(a, b);
    }
}
