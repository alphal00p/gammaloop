//! Unit tests of the direct (coloured-vertex) method's projection and
//! re-embedding of a coloured child's constant ([`LorentzCtx::projected_constant`],
//! [`LorentzCtx::embed_barred_ports`], [`LorentzCtx::refuse_unembedded_barred_port`]).

use eyre::Result;
use idenso::{CookMode, CookSettings, tensor::SymbolicTensor};
use spenso::structure::representation::{BaseRepName, Minkowski, RepName};
use symbolica::{
    atom::{Atom, AtomCore},
    function, symbol,
};

use super::{BmhvDirectSettings, DirectOption, LorentzCtx};
use crate::{
    initialisation::test_initialise,
    model::Model,
    utils::GS,
    uv::{BmhvSchemeSettings, UVgenerationSettings, UvLorentzScheme},
};

/// The direct method on the two-loop toy's model, whose `regularization` block declares `d`, `dh`, `eps` and `eta`
/// (the direct method takes no symbols override).
fn direct_ctx() -> Result<LorentzCtx> {
    let settings = UVgenerationSettings {
        lorentz_scheme: UvLorentzScheme::BmhvDirect(BmhvDirectSettings {
            direct_option: DirectOption::A,
            publication_manifest_sha256: None,
            bmhv: BmhvSchemeSettings::default(),
        }),
        ..Default::default()
    };
    Ok(LorentzCtx::new(&settings, &toy_model()?)?)
}

fn toy_model() -> Result<Model> {
    Model::from_json(include_str!(
        "../../tests/resources/uv_bmhv/toy_two_loop/toy_model.json"
    ))
    .map_err(|error| eyre::eyre!("the toy model: {error:?}"))
}

fn s(name: &str) -> Atom {
    Atom::var(symbol!(format!("lorentz_direct_tests::{name}")))
}

fn hat() -> Atom {
    Atom::var(symbol!("UFO::dh"))
}

fn mink(dimension: Atom, label: &str) -> Atom {
    Minkowski {}.to_symbolic([dimension, s(label)])
}

fn p(n: i64, slot: Atom) -> Atom {
    function!(GS.external_mom, n, slot)
}

/// `P` term by term: the terms of a constant carry the open external index `a`
/// in the full, the hatted and the barred space, a sum the tensor inference
/// refuses as a whole; projected term by term the full term gives its barred
/// part, the hatted term vanishes, the barred one stays: `P[x P^a_full + y
/// P^a_hat + z P^a_bar] = (x + z) P^a_bar`.
#[test]
fn projected_constant_acts_term_by_term() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let (x, y, z) = (s("x"), s("y"), s("z"));
    let constant = &x * p(0, mink(Atom::var(GS.dim), "a"))
        + &y * p(0, mink(hat(), "a"))
        + &z * p(0, mink(Atom::num(4), "a"));
    let cooking = CookSettings::indices()
        .with_mode(CookMode::ReversibleEncoding)
        .with_representation_payloads(true, true);
    assert!(
        SymbolicTensor::infer(cooking.try_cook(constant.expand().as_view())?).is_err(),
        "the fixture's sum is refused by the inference as a whole"
    );
    let projected = ctx.projected_constant(&constant)?;
    let expected = (&x + &z) * p(0, mink(Atom::num(4), "a"));
    assert_eq!(projected.expand(), expected.expand());
    Ok(())
}

fn x(slot: Atom) -> Atom {
    function!(symbol!("lorentz_direct_tests::X"), slot)
}

fn y(slot: Atom) -> Atom {
    function!(symbol!("lorentz_direct_tests::Y"), slot)
}

fn port(k: usize) -> Atom {
    Atom::var(symbol!(format!("gammalooprs_uv_direct::port{k}")))
}

fn mink_atom(dimension: Atom, label: Atom) -> Atom {
    Minkowski {}.to_symbolic([dimension, label])
}

fn bar(outer: Atom, inner: Atom) -> Atom {
    function!(idenso::dirac::BMHV.bar, outer, inner)
}

/// The refusal's variant name (`Debug`).
fn refusal_name(result: Result<(), super::LorentzError>) -> String {
    match result {
        Ok(()) => "admitted".into(),
        Err(error) => format!("{error:?}")
            .split([' ', '{', '('])
            .next()
            .unwrap_or_default()
            .to_owned(),
    }
}

/// The re-embedding per term: an open barred port `a` of each term gets the
/// label `port0` of ITS term, so two terms with the same open port get the same
/// embedding and merge; a term that already holds `port0` (a summed pair) gets
/// `port1`; a summed pair `b` (also as a square, a power counted with its
/// exponent) is not embedded.
#[test]
fn embedding_labels_ports_per_term_and_counts_powers() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let four = || Atom::num(4);
    let full = || Atom::var(GS.dim);
    let a = || s("a");
    let b = || s("b");
    // X(a) Y(b)^2 + 2 X(a) Y(b)^2: one term after expansion, a open, b a pair
    let squared = x(mink_atom(four(), a())) * y(mink_atom(four(), b())).pow(2);
    let embedded = ctx.embed_barred_ports(&squared)?;
    let expected = x(mink_atom(four(), port(0)))
        * y(mink_atom(four(), b())).pow(2)
        * bar(mink_atom(full(), a()), mink_atom(four(), port(0)));
    assert_eq!(embedded.expand(), expected.expand());
    // two terms with their own open port each: port0 in both
    let two = x(mink_atom(four(), a())) * s("c1") + y(mink_atom(four(), a())) * s("c2");
    let embedded = ctx.embed_barred_ports(&two)?;
    let expected = (x(mink_atom(four(), port(0))) * s("c1") + y(mink_atom(four(), port(0))) * s("c2"))
        * bar(mink_atom(full(), a()), mink_atom(four(), port(0)));
    assert_eq!(embedded.expand(), expected.expand());
    // a term that holds port0 as a summed pair: its open port gets port1
    let held = x(mink_atom(four(), a())) * y(mink_atom(four(), port(0))).pow(2);
    let embedded = ctx.embed_barred_ports(&held)?;
    let expected = x(mink_atom(four(), port(1)))
        * y(mink_atom(four(), port(0))).pow(2)
        * bar(mink_atom(full(), a()), mink_atom(four(), port(1)));
    assert_eq!(embedded.expand(), expected.expand());
    // a square of a vector with a summed barred index alone: nothing to embed
    let pair = y(mink_atom(four(), b())).pow(2);
    assert_eq!(ctx.embed_barred_ports(&pair)?.expand(), pair.expand());
    Ok(())
}

/// The sewing check against the projected term `X(mink(4, a))`: the correct
/// embedding passes; refused by name: the port left unembedded, `PiHat` for
/// `PiBar`, an outer label that is not `a`, an outer slot that is not full (`a`
/// stays a single barred slot), a free inner port beside an unembedded one, a
/// `PiBar` twice, a barred label three times.
#[test]
fn the_sewing_check_refuses_malformed_embeddings() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let four = || Atom::num(4);
    let full = || Atom::var(GS.dim);
    let a = || s("a");
    let projected = x(mink_atom(four(), a()));
    let check =
        |embedded: Atom| refusal_name(ctx.refuse_unembedded_barred_port(projected.as_view(), &embedded, None));
    let good = x(mink_atom(four(), port(0))) * bar(mink_atom(full(), a()), mink_atom(four(), port(0)));
    assert_eq!(check(good.clone()), "admitted");
    assert_eq!(check(projected.clone()), "UnembeddedBarredPort");
    let hat = x(mink_atom(four(), port(0)))
        * function!(idenso::dirac::BMHV.hat, mink_atom(full(), a()), mink_atom(four(), port(0)));
    assert_eq!(check(hat), "MalformedEmbedding");
    let wrong_label =
        x(mink_atom(four(), port(0))) * bar(mink_atom(full(), s("other")), mink_atom(four(), port(0)));
    assert_eq!(check(wrong_label), "MalformedEmbedding");
    // an outer slot in the barred space leaves `a` a single barred slot
    let barred_outer = x(mink_atom(four(), port(0))) * bar(mink_atom(four(), a()), mink_atom(four(), port(0)));
    assert_eq!(check(barred_outer), "UnembeddedBarredPort");
    let free_inner = x(mink_atom(four(), a())) * bar(mink_atom(full(), a()), mink_atom(four(), port(0)));
    assert_eq!(check(free_inner), "UnembeddedBarredPort");
    let twice = good.clone() * bar(mink_atom(full(), a()), mink_atom(four(), port(0)));
    assert_ne!(check(twice), "admitted");
    let thrice = good * y(mink_atom(four(), port(0)));
    assert_eq!(check(thrice), "MalformedEmbedding");
    Ok(())
}

/// The sewing check requires the EXACT attachments: undoing the embedding must
/// give the projected term. Refused by name (`MalformedEmbedding`): crossed
/// ports `X(i) Y(j) PiBar(a, j) PiBar(b, i)` for `X(a) Y(b)` (both counts two,
/// the sorted labels equal), swapped outer labels on `T(a, b)`, two embeddings
/// sharing one inner port detached from `T(d0, d0)`, and a power of a projector
/// (`PiHat(..)^2`, `PiBar(mink(d, mu), mink(d, nu))^2`), which the count did
/// not read. The correct embedding is admitted. Before the fix every malformed
/// one was admitted.
#[test]
fn the_sewing_check_requires_the_exact_attachments() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let four = || Atom::num(4);
    let full = || Atom::var(GS.dim);
    let barred = |name: &str| mink_atom(four(), s(name));
    let inner = |n: usize| mink_atom(four(), port(n));
    let outer = |name: &str| mink_atom(full(), s(name));
    let t = |i: Atom, j: Atom| function!(symbol!("lorentz_direct_tests::T"), i, j);
    let check = |projected: &Atom, embedded: Atom| {
        refusal_name(ctx.refuse_unembedded_barred_port(projected.as_view(), &embedded, None))
    };
    let two = x(barred("a")) * y(barred("b"));
    let good = x(inner(0)) * y(inner(1)) * bar(outer("a"), inner(0)) * bar(outer("b"), inner(1));
    assert_eq!(check(&two, good.clone()), "admitted");
    let crossed = x(inner(0)) * y(inner(1)) * bar(outer("a"), inner(1)) * bar(outer("b"), inner(0));
    assert_eq!(check(&two, crossed), "MalformedEmbedding", "crossed ports");
    let tensor = t(barred("a"), barred("b"));
    let good_tensor = t(inner(0), inner(1)) * bar(outer("a"), inner(0)) * bar(outer("b"), inner(1));
    assert_eq!(check(&tensor, good_tensor), "admitted");
    let swapped = t(inner(0), inner(1)) * bar(outer("b"), inner(0)) * bar(outer("a"), inner(1));
    assert_eq!(check(&tensor, swapped), "MalformedEmbedding", "swapped labels");
    let detached = t(barred("d0"), barred("d0")) * bar(outer("a"), inner(0)) * bar(outer("b"), inner(0));
    assert_eq!(check(&tensor, detached), "MalformedEmbedding", "a shared inner port");
    let one = x(barred("a"));
    let good_one = x(inner(0)) * bar(outer("a"), inner(0));
    let hat_squared = function!(idenso::dirac::BMHV.hat, outer("mu"), mink_atom(s("dh"), s("y"))).pow(Atom::num(2));
    assert_eq!(check(&one, good_one.clone() * hat_squared), "MalformedEmbedding", "PiHat^2");
    let bar_squared = bar(outer("mu"), outer("nu")).pow(Atom::num(2));
    assert_eq!(check(&one, good_one * bar_squared), "MalformedEmbedding", "PiBar^2");
    Ok(())
}

/// Only the ports that were FULL before `P` are re-embedded: in `P0(mink(4, a))
/// P1(mink(d, b))` the barred port `a` (a slot the graph writes barred, as
/// chiral QED's photon) stays open in the barred space after `P`, as the pole
/// has it; the full port `b` becomes barred under `P` and is re-embedded into
/// `mink(d, b)`. The check admits the open `a` and refuses `b` left unembedded.
#[test]
fn only_ports_full_before_the_projection_are_re_embedded() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let four = || Atom::num(4);
    let full = || Atom::var(GS.dim);
    let constant = p(0, mink_atom(four(), s("a"))) * p(1, mink_atom(full(), s("b")));
    let embedded = ctx.projected_and_embedded(&constant)?;
    let expected = p(0, mink_atom(four(), s("a")))
        * p(1, mink_atom(four(), port(0)))
        * bar(mink_atom(full(), s("b")), mink_atom(four(), port(0)));
    assert_eq!(embedded.expand(), expected.expand());
    let projected = p(0, mink_atom(four(), s("a"))) * p(1, mink_atom(four(), s("b")));
    let ports = std::collections::BTreeSet::from([s("b").to_canonical_string()]);
    let check = |candidate: Atom| {
        refusal_name(ctx.refuse_unembedded_barred_port(projected.as_view(), &candidate, Some(&ports)))
    };
    assert_eq!(check(expected), "admitted");
    assert_eq!(check(projected.clone()), "UnembeddedBarredPort", "b must be embedded");
    Ok(())
}

/// The projected constant holds no compact vector inside the Levi-Civita
/// tensor: a child's `epsilon^0` coefficient written in components with a
/// momentum SUM in a slot (`epsilon(mink(d, c1), a, b, mink(d, c2)) (Q4 +
/// Q6)(mink(d, c1)) Q1(mink(d, c2))`, the form `after_integration` gives) is
/// projected by `P`, whose contraction packs the momenta back into compact
/// arguments; the result is written in components again, so no argument of
/// `spenso::epsilon` is a compact vector or a sum, and it equals the barred
/// projection `epsilon(abar, bbar, ...) (Q4bar + Q6bar) Q1bar` BY VALUE (the
/// engine's canonical form of the difference is empty).
#[test]
fn the_projected_constant_holds_no_compact_vector_in_the_levi_civita_tensor() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let full = || Atom::var(GS.dim);
    let four = || Atom::num(4);
    let q = |edge: i64, slot: Atom| function!(GS.emr_mom, edge, slot);
    let levi_civita = |slots: [Atom; 4]| idenso::epsilon::epsilon(slots);
    let constant = levi_civita([mink(full(), "c1"), mink(full(), "a"), mink(full(), "b"), mink(full(), "c2")])
        * (q(4, mink(full(), "c1")) + q(6, mink(full(), "c1")))
        * q(1, mink(full(), "c2"));
    let projected = ctx.projected_constant(&constant)?;
    // no compact vector and no sum inside the Levi-Civita tensor
    let mut compact_inside = Vec::new();
    projected.as_view().visitor(&mut |part| {
        if let symbolica::atom::AtomView::Fun(function) = part
            && function.get_symbol() == *idenso::epsilon::EPSILON_SYMBOL
        {
            for argument in function.iter() {
                let is_slot = matches!(argument, symbolica::atom::AtomView::Fun(slot)
                    if slot.get_symbol() == Minkowski::selfless_symbol() && slot.get_nargs() == 2);
                if !is_slot {
                    compact_inside.push(argument.to_canonical_string());
                }
            }
            return false;
        }
        true
    });
    assert!(compact_inside.is_empty(), "compact arguments left in epsilon: {compact_inside:?} in {projected}");
    let expected = levi_civita([mink(four(), "c1"), mink(four(), "a"), mink(four(), "b"), mink(four(), "c2")])
        * (q(4, mink(four(), "c1")) + q(6, mink(four(), "c1")))
        * q(1, mink(four(), "c2"));
    let difference = std::collections::BTreeMap::from([((0u32, 0u32), (&projected - &expected).expand())]);
    let (canonical, _, _) = ctx.canonical_keys_reporting(&difference)?;
    assert!(canonical.is_empty(), "the projection differs from the barred tensor: {canonical:?}");
    Ok(())
}

/// The key guard of the direct method: a key holding a symbol named like the
/// model's evanescent tag (`UFO::eta`: the direct method produces no tag) is
/// refused by name; the same key without it passes.
#[test]
fn the_direct_key_guard_refuses_the_tag() -> Result<()> {
    test_initialise()?;
    let ctx = direct_ctx()?;
    let model = toy_model()?;
    let guard = crate::uv::evaluation::KeyValueGuard::of(&ctx, &model).expect("the guard of the BMHV scheme");
    let tagged = crate::uv::evaluation::LaurentKeys::from([((0, 1), Atom::var(symbol!("UFO::eta")) * s("x"))]);
    let refusal = guard.check(&tagged, "test").expect_err("the tag in a direct key");
    assert!(format!("{refusal:?}").contains("evanescent tag"), "{refusal:?}");
    guard.check(&crate::uv::evaluation::LaurentKeys::from([((0, 1), s("x"))]), "test")?;
    Ok(())
}

/// The sha256 of a tagged settings file (`settings_tagged_accepted.toml`), which the publication-manifest tests use.
const TAGGED_SETTINGS_SHA256: &str = "2ee5a4089920ab04f69fb2c7bd27f1a1366c31e94b6f32e02aa21a17842a2043";

/// The field `publication_manifest_sha256` is the DIRECT variant's only, so a tagged settings file written before it
/// (its bytes pinned by their sha256, the frozen `settings_sha256`) keeps its bytes and its parse: it still hashes to
/// the frozen value, parses to `Bmhv`, and its JSON re-serialization holds no direct field and reads back to the same
/// value; the same file's scheme WITH the key is refused (the tagged type denies unknown fields).
#[test]
fn a_tagged_settings_file_keeps_its_bytes_and_its_parse() {
    use sha2::{Digest, Sha256};
    let bytes = include_bytes!("../../tests/resources/uv_bmhv/settings_tagged_accepted.toml");
    assert_eq!(format!("{:x}", Sha256::digest(bytes)), TAGGED_SETTINGS_SHA256, "the file's bytes");
    let document: toml::Value = toml::from_str(std::str::from_utf8(bytes).unwrap()).unwrap();
    let table = document["global"]["generation"]["uv"]["lorentz_scheme"].clone();
    let scheme: UvLorentzScheme = table.clone().try_into().unwrap();
    let UvLorentzScheme::Bmhv(settings) = &scheme else {
        panic!("the tagged file parses to {scheme:?}")
    };
    assert_eq!(settings.max_split_gammas, 1000);
    let json = serde_json::to_value(&scheme).unwrap();
    assert_eq!(json["scheme"], "bmhv");
    for field in ["publication_manifest_sha256", "direct_option"] {
        assert!(json.get(field).is_none(), "the tagged re-serialization holds {field}: {json}");
    }
    assert_eq!(serde_json::from_value::<UvLorentzScheme>(json).unwrap(), scheme);
    let mut pinned = table;
    pinned
        .as_table_mut()
        .unwrap()
        .insert("publication_manifest_sha256".into(), toml::Value::String(TAGGED_SETTINGS_SHA256.into()));
    assert!(pinned.try_into::<UvLorentzScheme>().is_err(), "a tagged method with the key is refused");
}

/// a direct settings value with the key carries it (validated) and writes it back; without the key it is `None` and
/// not written (a direct settings file without the key keeps its bytes); a malformed digest (upper case, short, a
/// non-hex digit, empty, a number) is refused, by name where it is a text.
#[test]
fn the_publication_manifest_pin_is_direct_only_and_validated() {
    use super::Sha256Hex;
    let direct = |pin: Option<serde_json::Value>| {
        let mut value = serde_json::json!({"scheme": "bmhv_direct", "direct_option": "A"});
        if let Some(pin) = pin {
            value["publication_manifest_sha256"] = pin;
        }
        serde_json::from_value::<UvLorentzScheme>(value)
    };
    let with = direct(Some(TAGGED_SETTINGS_SHA256.into())).unwrap();
    let UvLorentzScheme::BmhvDirect(settings) = &with else { panic!("{with:?}") };
    assert_eq!(settings.publication_manifest_sha256.as_ref().map(Sha256Hex::as_str), Some(TAGGED_SETTINGS_SHA256));
    assert_eq!(serde_json::to_value(&with).unwrap()["publication_manifest_sha256"], TAGGED_SETTINGS_SHA256);
    let without = direct(None).unwrap();
    let UvLorentzScheme::BmhvDirect(settings) = &without else { panic!("{without:?}") };
    assert_eq!(settings.publication_manifest_sha256, None);
    assert!(
        serde_json::to_value(&without).unwrap().get("publication_manifest_sha256").is_none(),
        "None is not written"
    );
    let short = &TAGGED_SETTINGS_SHA256[1..];
    for bad in [
        serde_json::Value::from(TAGGED_SETTINGS_SHA256.to_uppercase()),
        short.into(),
        format!("{short}g").into(),
        "".into(),
        42.into(),
    ] {
        let error = direct(Some(bad.clone())).expect_err("a malformed digest is refused").to_string();
        if bad.is_string() {
            assert!(error.contains("InvalidSha256Hex"), "{bad}: {error}");
        }
    }
}

/// the settings schema names the field in the direct variant only, as generated now and in the tracked generated
/// files (`assets/schemas`): every object whose properties hold it is the variant whose `scheme` is
/// `bmhv_direct`, and the digest's schema is inlined there (no shared definition is added).
#[test]
fn the_settings_schema_names_the_pin_in_the_direct_variant_only() {
    use serde_json::Value;
    fn holders<'a>(value: &'a Value, found: &mut Vec<&'a Value>) {
        match value {
            Value::Object(object) => {
                if object.get("properties").and_then(|p| p.get("publication_manifest_sha256")).is_some() {
                    found.push(value);
                }
                object.values().for_each(|child| holders(child, found));
            }
            Value::Array(items) => items.iter().for_each(|child| holders(child, found)),
            _ => {}
        }
    }
    let generated = serde_json::to_value(schemars::schema_for!(UvLorentzScheme)).unwrap();
    let assets = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("../../assets/schemas");
    let mut documents = vec![("generated now".to_owned(), generated)];
    for file in ["global.json", "runhistory.json", "runtime.json"] {
        let text = std::fs::read_to_string(assets.join(file)).unwrap();
        documents.push((file.to_owned(), serde_json::from_str(&text).unwrap()));
    }
    for (name, document) in &documents {
        let mut found = Vec::new();
        holders(document, &mut found);
        if name != "runtime.json" {
            assert!(!found.is_empty(), "{name}: the field is not in the schema");
        }
        for holder in found {
            assert_eq!(holder["properties"]["scheme"]["const"], "bmhv_direct", "{name}: the field outside the variant");
            assert_eq!(holder["properties"]["publication_manifest_sha256"].to_string().matches("Sha256Hex").count(), 0);
        }
        assert!(document.get("$defs").and_then(|defs| defs.get("Sha256Hex")).is_none(), "{name}: a shared definition");
    }
}

/// The canonical form numbers the indices of a denominator and those of the text around it from the same beginning,
/// `dot(p, q)^-1 T(a, b) U(a, b)` as `(p(1) q(1))^-1 T(1, 2) U(1, 2)`. Such a text gets no key, and the key writer
/// refuses it.
#[test]
fn an_index_in_a_denominator_has_no_canonical_form() -> Result<()> {
    test_initialise()?;
    let lorentz = direct_ctx()?;
    let four = || Atom::num(4);
    let open = |n: i64| p(n, Minkowski {}.to_symbolic([four()]));
    let tag = &spenso::network::tags::SPENSO_TAG;
    let heads = ["T", "U", "V", "W"]
        .map(|name| tag.tensor_symbol(&format!("lorentz_direct_tests::{name}")));
    let closed = |first: usize, one: &str, other: &str| {
        let slots = [mink(four(), one), mink(four(), other)];
        function!(heads[first], &slots[0], &slots[1])
            * function!(heads[first + 1], &slots[0], &slots[1])
    };
    let dot = function!(tag.dot, open(1), open(2));
    let keys = |value: &Atom| {
        let _watch = crate::uv::index_guards::Watch::start("G");
        lorentz.canonical_keys(&std::collections::BTreeMap::from([((0, 0), value.clone())]))
    };

    let square = closed(0, "a", "b");
    assert!(matches!(
        super::canonical_key_full(&square),
        super::CanonicalKeyResult::Key(..)
    ));
    let below = &square * dot.pow(-1);
    assert!(matches!(
        super::canonical_key_full(&below),
        super::CanonicalKeyResult::Unsupported
    ));
    assert_eq!(
        super::refusal_of_the_canonical_form(&below),
        "an index in a denominator of the canonical form"
    );
    // the key writer hides the scalar products; what else stands in a denominator is a scalar product of the result, or
    // is refused
    let own = |a: &str| p(1, mink(four(), a)) * p(2, mink(four(), a));
    keys(&own("a"))?;
    keys(&(own("a") * dot.pow(-1)))?;
    let one_slot = p(1, mink(four(), "c")).pow(-1);
    for inside in [
        own("a") * (own("c") + s("m")).pow(-1),
        own("a") * (own("a") + s("m")).pow(-1),
        own("a") * own("c").pow(-1),
        own("a") * &one_slot * p(2, mink(four(), "c")).pow(-1),
        &one_slot * p(2, mink(four(), "c")),
    ] {
        let written = keys(&inside);
        println!("BELOW | {inside} | {written:?}");
        if let Ok(written) = written {
            for value in written.values() {
                assert_eq!(
                    idenso::copies::in_a_denominator(value.as_view()),
                    None,
                    "{value}"
                );
            }
        }
        let refused = crate::uv::index_guards::no_index_below("canonical labels", inside.as_view());
        assert!(format!("{:#}", refused.expect_err("an index")).contains("canonical labels"));
    }
    Ok(())
}
