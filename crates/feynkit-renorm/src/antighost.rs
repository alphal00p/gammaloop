//! The antighost vertices of the stored `src_A~` coordinates ("src_A~ -> src_A
//! + d agh").
//!
//! A bookkeeping-B\* remainder (`E<L>`, `hatDelta<L>`) is stored without
//! antighost or auxiliary classes: it is a functional of
//! `src_A~ = src_A + d agh` (full `d`-dimensional derivative) written through
//! its `src_A` coordinates only. Its vertices with an `agh` leg are generated
//! by the substitution in the continuation of the stored coordinate
//! ([`crate::store::shift_gauge_sources`], W-form: a hatted or barred object
//! carrying the index carries the momentum; no full object is introduced).
//! [`RemainderImages`] is the rule the writer applies to every
//! bookkeeping-B\* vertex entry of an insertion model
//! ([`crate::writer::WriterOptions::antighost`]); it reproduces the oracle's
//! `with_antighost_images`:
//!
//! * every key `F` is written as `F[src_A -> src_A + d agh]` of its classes
//!   without an antighost or auxiliary leg;
//! * a class with such a leg that the entry already holds must be exactly
//!   that image (zero test of the difference), else the entry is refused by
//!   name (never shifted twice);
//! * per key the `src_A` classes and the antighost classes of their image are
//!   recorded (an empty list: the image is a computed zero), keys printed as
//!   `"e"` for `r = 0` and `"r,e"` otherwise; no record when no class of the
//!   entry has a gauge source (the file is then written as without the rule).
//!
//! An ordinary loop entry (`deltaS<L>`, `DeltaS<L>`, role not B\*) is stored
//! on the all-order basis, whose elements carry their antighost images: its
//! agh vertices are already in the entry. [`RemainderImages`] checks that
//! (an ordinary entry whose antighost classes are not the image of its
//! `src_A` classes is refused by name), so that `DeltaS<L>` with a `src_A~`
//! coordinate is never written without its agh vertices either.

use std::collections::{BTreeMap, BTreeSet};

use symbolica::atom::{Atom, AtomCore, Symbol};

use crate::{
    fields::{FieldKind, FieldTable},
    functional::{Density, FunctionalError, LocalFunctional},
    spec::Model,
    store::{Bookkeeping, LaurentKey, StoreEntry, json::Json, shift_gauge_sources},
    writer::{AntighostRule, WriterError},
};

/// One source class of a key and the antighost classes of its image.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SourceRow {
    /// The class with a gauge BRST-source leg.
    pub source_class: Vec<String>,
    /// The classes of `F[src_A -> src_A + d agh] - F` on that class that are
    /// not zero (empty: a computed zero).
    pub antighost_classes: Vec<Vec<String>>,
}

/// An entry as a functional of `src_A~` and its record.
#[derive(Clone, Debug)]
pub struct Images {
    /// The entry to write (same name and keys).
    pub entry: StoreEntry,
    /// Per key, the source classes (only keys with one).
    pub record: BTreeMap<LaurentKey, Vec<SourceRow>>,
}

impl Images {
    /// The record as the oracle writes it into
    /// `extensions.hepkit_renorm.insertion_model.antighost_images[entry]`;
    /// `None` when no key has a source class.
    pub fn to_json(&self) -> Option<Json> {
        if self.record.is_empty() {
            return None;
        }
        let strings = |c: &[String]| Json::Array(c.iter().map(|s| Json::Str(s.clone())).collect());
        Some(Json::Object(
            self.record
                .iter()
                .map(|(&(r, e), rows)| {
                    let key = if r == 0 {
                        e.to_string()
                    } else {
                        format!("{r},{e}")
                    };
                    let rows = rows
                        .iter()
                        .map(|row| {
                            Json::Object(vec![
                                ("source_class".to_owned(), strings(&row.source_class)),
                                (
                                    "antighost_classes".to_owned(),
                                    Json::Array(
                                        row.antighost_classes.iter().map(|c| strings(c)).collect(),
                                    ),
                                ),
                            ])
                        })
                        .collect();
                    (key, Json::Array(rows))
                })
                .collect(),
        ))
    }
}

/// The rule of the remainders (module documentation). `dimensions`: those of
/// the zero tests (default `6, 8`), to which each test adds the dimensions
/// rule 1 derives from the object it decides ([`crate::orders::zero_dimensions`]).
#[derive(Clone, Debug)]
pub struct RemainderImages {
    /// The dimensions of the zero tests (each `>= 4`; at least one).
    pub dimensions: Vec<usize>,
}

impl Default for RemainderImages {
    fn default() -> Self {
        RemainderImages {
            dimensions: vec![6, 8],
        }
    }
}

fn refused(entry: &str, reason: impl Into<String>) -> WriterError {
    WriterError::Entry {
        entry: entry.to_owned(),
        reason: reason.into(),
    }
}

/// The gauge BRST sources of the factors that have an antighost.
pub fn gauge_sources(model: &Model) -> BTreeSet<String> {
    let fields = model.fields();
    model
        .group()
        .factors()
        .iter()
        .filter(|f| fields.get(&format!("agh_{}", f.name())).is_some())
        .filter_map(|f| fields.get(f.name()).and_then(|i| i.source.clone()))
        .collect()
}

pub(crate) fn excluded(fields: &FieldTable, class: &[&str]) -> bool {
    class.iter().any(|x| {
        matches!(
            fields.get(x).map(|i| i.kind),
            Some(FieldKind::Antighost | FieldKind::Auxiliary)
        )
    })
}

fn sorted(class: &[impl AsRef<str>]) -> Vec<String> {
    let mut v: Vec<String> = class.iter().map(|s| s.as_ref().to_owned()).collect();
    v.sort();
    v
}

/// The monomials of `f` whose leg class satisfies `keep`.
pub(crate) fn restrict(
    fields: &FieldTable,
    f: &LocalFunctional,
    keep: impl Fn(&[&str]) -> bool,
) -> Result<LocalFunctional, FunctionalError> {
    let monos = f
        .density()
        .monomials()?
        .into_iter()
        .filter(|m| keep(&m.fields()));
    LocalFunctional::integrate(Density::from_monomials(fields, monos)?)
}

fn on_class(
    fields: &FieldTable,
    f: &LocalFunctional,
    class: &[String],
) -> Result<LocalFunctional, FunctionalError> {
    let same = sorted(class);
    restrict(fields, f, |c| sorted(c) == same)
}

impl RemainderImages {
    fn zero(&self, model: &Model, f: &LocalFunctional) -> Result<bool, WriterError> {
        // the written-zero short cut behind the field check (orders::written_zero) the step's
        // fields (orders::step_zero_fields)
        let zero_fields = crate::orders::step_zero_fields(model);
        if crate::orders::written_zero(model, f, &zero_fields)
            .map_err(|e| WriterError::Form(e.to_string()))?
        {
            return Ok(true);
        }
        let fields = model.fields();
        // pi of the loop factor at a fixed rational (named constants are refused by the writer)
        let expr = f
            .density()
            .expression()
            .replace(Atom::var(Symbol::PI).to_pattern())
            .with((Atom::num(7) / Atom::num(3)).to_pattern());
        let g = LocalFunctional::integrate(Density::from_expression(fields, &expr)?)?;
        // the one recorded zero decision of the crate: rule 1 on the object as delivered with the
        // rule's dimensions added (never fewer), two primes (rule 3), the exact reduction against
        // the dimensions; a decision the dimensions took alone is refused
        crate::orders::zero_in_check_in(
            model,
            &g,
            &self.dimensions,
            "zero test of a remainder image",
            &zero_fields,
        )
        .map_err(|e| WriterError::Form(e.to_string()))
    }

    /// The entry as a functional of `src_A~` with its record (module
    /// documentation). Any entry that is not a bookkeeping-B\* vertex entry is
    /// returned unchanged with an empty record.
    pub fn images(&self, model: &Model, entry: &StoreEntry) -> Result<Images, WriterError> {
        if entry.bookkeeping != Bookkeeping::B || !entry.vertex {
            return Ok(Images {
                entry: entry.clone(),
                record: BTreeMap::new(),
            });
        }
        let fields = model.fields();
        let sources = gauge_sources(model);
        let mut out = entry.clone();
        let mut record = BTreeMap::new();
        for (key, f) in &entry.laurent {
            let held: Vec<Vec<String>> = f
                .leg_classes(fields)?
                .into_iter()
                .filter(|c| {
                    let c: Vec<&str> = c.iter().map(String::as_str).collect();
                    excluded(fields, &c)
                })
                .collect();
            let kept = restrict(fields, f, |c| !excluded(fields, c))?;
            let image = shift_gauge_sources(model, &kept)?;
            for c in &held {
                let d = LocalFunctional::integrate(
                    on_class(fields, f, c)?.density() - on_class(fields, &image, c)?.density(),
                )?;
                if !self.zero(model, &d)? {
                    return Err(refused(
                        &entry.name,
                        format!(
                            "key {key:?}: the class {c:?} has an antighost or auxiliary leg and is not the src_A -> src_A + d agh image of the other classes (GENERAL_BOOKKEEPING 2.2)"
                        ),
                    ));
                }
            }
            let mut rows = Vec::new();
            for c in kept.leg_classes(fields)? {
                if !c.iter().any(|x| sources.contains(x)) {
                    continue;
                }
                let own = on_class(fields, &kept, &c)?;
                let shifted = LocalFunctional::integrate(
                    shift_gauge_sources(model, &own)?.density() - own.density(),
                )?;
                let mut images = Vec::new();
                for x in shifted.leg_classes(fields)? {
                    if !self.zero(model, &on_class(fields, &shifted, &x)?)? {
                        images.push(x);
                    }
                }
                rows.push(SourceRow {
                    source_class: c,
                    antighost_classes: images,
                });
            }
            if !rows.is_empty() {
                record.insert(*key, rows);
            }
            out.laurent.insert(*key, image);
        }
        Ok(Images { entry: out, record })
    }

    /// An ordinary loop vertex entry (not B\*): its antighost classes must be
    /// the `src_A -> src_A + d agh` image of its other classes (it is stored on
    /// the all-order basis, whose elements carry their images). Refused by
    /// name otherwise. Entries of loop order 0 and auxiliary entries are not
    /// checked.
    pub fn check_ordinary(&self, model: &Model, entry: &StoreEntry) -> Result<(), WriterError> {
        if entry.bookkeeping == Bookkeeping::B || !entry.vertex || entry.loop_order == 0 {
            return Ok(());
        }
        let fields = model.fields();
        let sources = gauge_sources(model);
        for (key, f) in &entry.laurent {
            let classes = f.leg_classes(fields)?;
            let touches = classes.iter().any(|c| {
                let v: Vec<&str> = c.iter().map(String::as_str).collect();
                excluded(fields, &v) || c.iter().any(|x| sources.contains(x))
            });
            if !touches {
                continue;
            }
            let kept = restrict(fields, f, |c| !excluded(fields, c))?;
            let image = shift_gauge_sources(model, &kept)?;
            let d = LocalFunctional::integrate(f.density() - image.density())?;
            if !self.zero(model, &d)? {
                return Err(refused(
                    &entry.name,
                    format!(
                        "key {key:?}: the antighost classes are not the src_A -> src_A + d agh image of the src_A classes (a src_A~ coordinate written without its agh vertices, GENERAL_BOOKKEEPING 2.2)"
                    ),
                ));
            }
        }
        Ok(())
    }
}

impl AntighostRule for RemainderImages {
    fn identity(&self) -> String {
        format!("RemainderImages {{ dimensions: {:?} }}", self.dimensions)
    }

    fn images(
        &self,
        model: &Model,
        entry: &StoreEntry,
    ) -> Result<(StoreEntry, Option<Json>), WriterError> {
        let i = RemainderImages::images(self, model, entry)?;
        let record = i.to_json();
        Ok((i.entry, record))
    }

    fn ordinary(&self, model: &Model, entry: &StoreEntry) -> Result<(), WriterError> {
        self.check_ordinary(model, entry)
    }
}
