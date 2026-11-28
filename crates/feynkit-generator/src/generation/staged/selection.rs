//! Resolve routed and built selectors while preserving completion and canonical-name origin.

#[cfg(test)]
use super::BuiltDiagramSet;
use super::{BTreeSet, GenerationError, NumeratorOptions, RoutedSet, Selection};
use feynkit_graph::{DiagramId, EdgeId, FeynmanDiagram};
use std::mem;

pub(super) struct Selectors<'a> {
    diagrams: Vec<&'a FeynmanDiagram>,
    complete: bool,
    canonical_names: bool,
}

/// The id of `diagram` restricted to the cuts in `forced`, when that drops some but not all of
/// its cuts.
fn restricted_id(
    diagram: &FeynmanDiagram,
    forced: &[BTreeSet<EdgeId>],
) -> Result<Option<DiagramId>, GenerationError> {
    if forced.is_empty() {
        return Ok(None);
    }
    let cuts = diagram
        .cuts()
        .iter()
        .filter(|cut| forced.contains(&cut.cut.iter().map(|h| h.edge).collect()))
        .cloned()
        .collect::<Vec<_>>();
    if cuts.is_empty() || cuts.len() == diagram.cuts().len() {
        return Ok(None);
    }
    Ok(Some(diagram.clone().with_cuts(cuts)?.id()?))
}

impl<'a> Selectors<'a> {
    pub(super) fn new(
        diagrams: impl IntoIterator<Item = &'a FeynmanDiagram>,
        complete: bool,
        canonical_names: bool,
    ) -> Self {
        Self {
            diagrams: diagrams.into_iter().collect(),
            complete,
            canonical_names,
        }
    }

    // A missing key in an incomplete set may identify a source that was never built.
    fn resolve_id(&self, id: DiagramId) -> Result<Option<usize>, GenerationError> {
        self.resolve_restricted_id(id, &[])
    }

    /// [`Self::resolve_id`], where a diagram also answers to the id of its restriction to the
    /// `forced` cuts. Ids cover the cuts, so that is the id its forced survivor carries.
    fn resolve_restricted_id(
        &self,
        id: DiagramId,
        forced: &[BTreeSet<EdgeId>],
    ) -> Result<Option<usize>, GenerationError> {
        let mut matches = Vec::new();
        for (index, diagram) in self.diagrams.iter().enumerate() {
            if diagram.id()? == id || restricted_id(diagram, forced)? == Some(id) {
                matches.push(index);
            }
        }
        match matches.as_slice() {
            [] if !self.complete => Ok(None),
            [] => Err(GenerationError::UnknownDiagramId { id }),
            [index] => Ok(Some(*index)),
            _ => Err(GenerationError::AmbiguousDiagramId {
                id,
                matches: matches.len(),
            }),
        }
    }

    fn resolve_name(&self, key: &str) -> Result<Option<usize>, GenerationError> {
        let (name, pin) = match key.split_once('@') {
            Some((name, prefix)) => {
                if name.is_empty()
                    || prefix.is_empty()
                    || prefix.len() > 32
                    || !prefix.bytes().all(|byte| byte.is_ascii_hexdigit())
                {
                    return Err(GenerationError::InvalidDiagramPin { pin: key.into() });
                }
                (name, Some(prefix.to_ascii_lowercase()))
            }
            None => (key, None),
        };
        // Sorting an interrupted enumeration gives provisional positions, not canonical names.
        if !self.canonical_names {
            return Ok(None);
        }
        let matches = self
            .diagrams
            .iter()
            .enumerate()
            .filter_map(|(index, diagram)| (diagram.name() == Some(name)).then_some(index))
            .collect::<Vec<_>>();
        if matches.len() > 1 {
            return Err(GenerationError::AmbiguousDiagramName {
                name: name.into(),
                matches: matches.len(),
            });
        }
        if let Some(prefix) = pin {
            let mut pinned = Vec::new();
            let mut locations = Vec::new();
            for (index, diagram) in self.diagrams.iter().enumerate() {
                let id = diagram.id()?;
                if id.to_string().starts_with(&prefix) {
                    pinned.push(index);
                    locations.push(format!("{}@{id}", diagram.name().unwrap_or("<unnamed>")));
                }
            }
            if pinned.len() > 1 {
                return Err(GenerationError::AmbiguousDiagramPin {
                    pin: key.into(),
                    locations,
                });
            }
            if let ([index], [pinned]) = (matches.as_slice(), pinned.as_slice())
                && index == pinned
            {
                return Ok(Some(*index));
            }
            // A retained canonical name proves a mismatch even if the pinned ID is absent.
            if !self.complete && matches.is_empty() {
                return Ok(None);
            }
            return Err(GenerationError::DiagramPinMismatch {
                pin: key.into(),
                name: name.into(),
                actual: matches
                    .first()
                    .map(|&index| self.diagrams[index].id())
                    .transpose()?
                    .map_or_else(|| "<absent>".into(), |id| id.to_string()),
                locations,
            });
        }
        match matches.first().copied() {
            None if self.complete => Err(GenerationError::UnknownDiagramName { name: name.into() }),
            index => Ok(index),
        }
    }

    pub(super) fn resolve_selection(
        &self,
        selection: &Selection,
    ) -> Result<(Option<BTreeSet<usize>>, BTreeSet<usize>), GenerationError> {
        let resolve = |names: Option<&BTreeSet<String>>, ids: Option<&BTreeSet<DiagramId>>| {
            let mut indices = BTreeSet::new();
            for name in names.into_iter().flatten() {
                if let Some(index) = self.resolve_name(name)? {
                    indices.insert(index);
                }
            }
            for &id in ids.into_iter().flatten() {
                if let Some(index) = self.resolve_restricted_id(id, &selection.forced_cuts)? {
                    indices.insert(index);
                }
            }
            Ok::<_, GenerationError>(indices)
        };
        let selected = (selection.selected_diagram_names.is_some()
            || selection.selected_diagram_ids.is_some())
        .then(|| {
            resolve(
                selection.selected_diagram_names.as_ref(),
                selection.selected_diagram_ids.as_ref(),
            )
        })
        .transpose()?;
        let vetoed = resolve(
            Some(&selection.vetoed_diagram_names),
            Some(&selection.vetoed_diagram_ids),
        )?;
        Ok((selected, vetoed))
    }

    fn bases<'b>(
        &self,
        options: &'b NumeratorOptions,
    ) -> Result<Vec<Option<&'b [EdgeId]>>, GenerationError> {
        if options.loop_momentum_bases.is_empty() && options.named_loop_momentum_bases.is_empty() {
            return Ok(vec![None; self.diagrams.len()]);
        }
        let mut bases = vec![None; self.diagrams.len()];
        for (id, basis) in &options.loop_momentum_bases {
            if let Some(index) = self.resolve_id(*id)? {
                bases[index] = Some(basis.as_slice());
            }
        }
        for (name, basis) in &options.named_loop_momentum_bases {
            let Some(index) = self.resolve_name(name)? else {
                continue;
            };
            if bases[index].is_some_and(|previous| previous != basis) {
                return Err(GenerationError::InvalidRequest(format!(
                    "conflicting loop-momentum bases for diagram key '{name}'"
                )));
            }
            bases[index] = Some(basis.as_slice());
        }
        Ok(bases)
    }
}

impl RoutedSet {
    pub(super) fn apply_loop_momentum_bases(&mut self) -> Result<(), GenerationError> {
        let selectors = Selectors::new(
            self.diagrams.iter().map(|d| &d.geometry),
            self.report.completed,
            self.canonical_names,
        );
        let bases = selectors.bases(&self.options)?;
        self.explicit_bases = bases
            .iter()
            .zip(&self.sources)
            .filter_map(|(basis, &source)| basis.is_some().then_some(source))
            .collect();
        self.diagrams = mem::take(&mut self.diagrams)
            .into_iter()
            .zip(bases)
            .map(|(mut diagram, basis)| {
                if let Some(basis) = basis {
                    diagram.geometry = diagram.geometry.with_loop_momentum_edges(basis)?;
                }
                Ok(diagram)
            })
            .collect::<Result<_, GenerationError>>()?;
        Ok(())
    }
}

#[cfg(test)]
impl BuiltDiagramSet {
    fn resolve_name(&self, name: &str) -> Result<Option<usize>, GenerationError> {
        Selectors::new(
            self.diagrams.iter(),
            self.report.completed,
            self.canonical_names,
        )
        .resolve_name(name)
    }
    // Exercise the same resolver on retained full outputs in the cancellation regressions.
    fn apply_loop_momentum_bases(&mut self) -> Result<(), GenerationError> {
        let bases = Selectors::new(
            self.diagrams.iter(),
            self.report.completed,
            self.canonical_names,
        )
        .bases(&self.options)?;
        self.explicit_bases = bases
            .iter()
            .zip(&self.sources)
            .filter_map(|(basis, &source)| basis.is_some().then_some(source))
            .collect();
        self.diagrams = mem::take(&mut self.diagrams)
            .into_iter()
            .zip(bases)
            .map(|(diagram, basis)| match basis {
                Some(basis) => Ok(diagram.with_loop_momentum_edges(basis)?),
                None => Ok(diagram),
            })
            .collect::<Result<_, GenerationError>>()?;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::generation::cases::Case;
    use crate::{
        Classes, GenerationControl, GraphGroupingOptions, Grouping, Naming, NumeratorOptions, Run,
        Stage,
    };
    use feynkit_graph::EdgeId;
    use num_bigint::BigUint;
    use std::collections::BTreeMap;
    use std::slice;
    use std::sync::Arc;

    fn fixture() -> BuiltDiagramSet {
        let case = Case::named("qed_eeaa_scalar_L1");
        let model = Arc::new(case.model());
        let run = Run::default().threads(1);
        case.request(&model)
            .generate(model, &run)
            .unwrap()
            .build(&case.numerators().with_naming(Naming::named()), &run)
            .unwrap()
    }

    #[test]
    fn pins_select_veto_and_report_where_a_diagram_moved() {
        let built = fixture();
        let run = Run::default().threads(1);
        let first = &built.diagrams[0];
        let name = first.name().unwrap();
        let id = first.id().unwrap();
        let pin = format!("{name}@{id}");
        let selected = built
            .select(&Selection::new().select_names([&pin]), &run)
            .unwrap();
        assert_eq!(selected.len(), 1);
        let hex = id.to_string();
        let width = (1..=32)
            .find(|&width| {
                built
                    .diagrams
                    .iter()
                    .filter(|diagram| diagram.id().unwrap().to_string().starts_with(&hex[..width]))
                    .count()
                    == 1
            })
            .unwrap();
        let short_pin = format!("{name}@{}", hex[..width].to_ascii_uppercase());
        assert_eq!(
            built
                .select(&Selection::new().select_names([short_pin]), &run)
                .unwrap()
                .len(),
            1
        );
        assert_eq!(selected.diagrams[0].id().unwrap(), id);
        assert_eq!(
            built
                .select(&Selection::new().veto_names([&pin]), &run)
                .unwrap()
                .len(),
            built.len() - 1
        );
        assert_eq!(
            built
                .select(&Selection::new().select_ids([id]), &run)
                .unwrap()
                .len(),
            1
        );
        assert!(
            built
                .select(&Selection::new().select_names(Vec::<String>::new()), &run)
                .unwrap()
                .is_empty()
        );
        let moved = format!("{}@{id}", built.diagrams[1].name().unwrap());
        let error = built
            .select(&Selection::new().select_names([moved]), &run)
            .unwrap_err();
        assert!(
            matches!(&error, GenerationError::DiagramPinMismatch { locations, .. }
            if locations == slice::from_ref(&pin))
        );
        assert!(error.to_string().contains(&pin));
        let absent_name = format!("removed-name@{id}");
        assert!(
            matches!(built.resolve_name(&absent_name), Err(GenerationError::DiagramPinMismatch { locations, .. }) if locations == [pin])
        );
        for pin in [
            format!("{name}@"),
            format!("{name}@xyz"),
            format!("{name}@{}", "a".repeat(33)),
            format!("@{id}"),
        ] {
            assert!(matches!(
                built.resolve_name(&pin),
                Err(GenerationError::InvalidDiagramPin { .. })
            ));
        }
        let absent = (0..)
            .map(DiagramId)
            .find(|id| !built.diagrams.iter().any(|d| d.id().unwrap() == *id))
            .unwrap();
        for selection in [
            Selection::new().select_names(["missing"]),
            Selection::new().veto_names(["missing"]),
        ] {
            assert!(matches!(
                built.select(&selection, &run),
                Err(GenerationError::UnknownDiagramName { .. })
            ));
        }
        for selection in [
            Selection::new().select_ids([absent]),
            Selection::new().veto_ids([absent]),
        ] {
            assert!(matches!(
                built.select(&selection, &run),
                Err(GenerationError::UnknownDiagramId { .. })
            ));
        }
        assert!(
            matches!(built.resolve_name(&format!("{name}@{absent}")), Err(GenerationError::DiagramPinMismatch { locations, .. }) if locations.is_empty())
        );
    }

    #[test]
    fn ambiguous_names_ids_and_pin_prefixes_are_errors() {
        let mut built = fixture();
        // More than 16 sources guarantee a collision among one-hex-digit prefixes.
        assert!(built.len() > 16);
        let mut prefixes = BTreeMap::new();
        let (name, prefix) = built
            .diagrams
            .iter()
            .find_map(|diagram| {
                let prefix = diagram.id().unwrap().to_string()[..1].to_owned();
                prefixes
                    .insert(prefix.clone(), ())
                    .map(|_| (diagram.name().unwrap(), prefix))
            })
            .unwrap();
        assert!(matches!(
            built.resolve_name(&format!("{name}@{prefix}")),
            Err(GenerationError::AmbiguousDiagramPin { .. })
        ));
        let first = built.diagrams[0].clone();
        let name = first.name().unwrap().to_owned();
        let id = first.id().unwrap();
        built.diagrams.push(first);
        assert!(matches!(
            built.resolve_name(&name),
            Err(GenerationError::AmbiguousDiagramName { .. })
        ));
        assert!(matches!(
            Selectors::new(
                built.diagrams.iter(),
                built.report.completed,
                built.canonical_names
            )
            .resolve_id(id),
            Err(GenerationError::AmbiguousDiagramId { .. })
        ));
    }

    #[test]
    fn named_basis_keys_validate_pins_and_survive_grouping() {
        let built = fixture();
        let run = Run::default().threads(1);
        let prepared = built.prepared.as_ref().unwrap();
        let diagram = &built.diagrams[0];
        let name = diagram.name().unwrap();
        let id = diagram.id().unwrap();
        let basis = &diagram.loop_momentum_basis().loop_edges;
        let pin = format!("{name}@{id}");
        let options = built
            .options
            .clone()
            .with_named_loop_momentum_basis(&pin, basis.iter().copied());
        let rerouted = prepared.build(&options, &run).unwrap();
        assert_eq!(
            rerouted.diagrams[0].loop_momentum_basis(),
            diagram.loop_momentum_basis()
        );
        let grouped = rerouted
            .group(&Grouping::UpToSign(GraphGroupingOptions::default()), &run)
            .unwrap();
        for group in grouped.groups() {
            let master = &grouped.diagrams[group.master];
            if master.name() == Some(name) {
                assert_eq!(master.loop_momentum_basis(), diagram.loop_momentum_basis());
            }
        }
        for key in [
            "missing".to_owned(),
            format!("{}@{id}", built.diagrams[1].name().unwrap()),
        ] {
            let options = built
                .options
                .clone()
                .with_named_loop_momentum_basis(key, basis.iter().copied());
            assert!(prepared.build(&options, &run).is_err());
        }
        let unknown = (0..)
            .map(DiagramId)
            .find(|id| !built.diagrams.iter().any(|d| d.id().unwrap() == *id))
            .unwrap();
        let options = built
            .options
            .clone()
            .with_loop_momentum_basis(unknown, basis.iter().copied());
        assert!(matches!(
            prepared.build(&options, &run),
            Err(GenerationError::UnknownDiagramId { .. })
        ));
        let unnamed =
            NumeratorOptions::default().with_named_loop_momentum_basis(pin, basis.iter().copied());
        assert!(matches!(
            prepared.build(&unnamed, &run),
            Err(GenerationError::NamesRequireNamedOutput)
        ));
    }

    #[test]
    fn cancelled_builds_defer_missing_basis_and_selection_keys() {
        let built = fixture();
        let prepared = built.prepared.as_ref().unwrap();
        let source = &built.diagrams[0];
        let name = source.name().unwrap();
        let id = source.id().unwrap();
        let pin = format!("{name}@{id}");
        let basis = &source.loop_momentum_basis().loop_edges;
        let cancelled = Run::default().threads(1);
        cancelled.cancellation().cancel();
        let active = Run::default().threads(1);
        let interrupted = built
            .select(&Selection::new().select_names(["not-visited"]), &cancelled)
            .unwrap();
        assert!(interrupted.is_empty());
        assert!(!interrupted.report().completed);
        for options in [
            built.options.clone(),
            built
                .options
                .clone()
                .with_named_loop_momentum_basis(name, basis.iter().copied()),
            built
                .options
                .clone()
                .with_named_loop_momentum_basis(&pin, basis.iter().copied()),
            built
                .options
                .clone()
                .with_loop_momentum_basis(id, basis.iter().copied()),
        ] {
            let partial = prepared.build(&options, &cancelled).unwrap();
            assert!(partial.is_empty());
            assert!(!partial.report().completed);
            for selection in [
                Selection::new().select_names([name]),
                Selection::new().select_names([&pin]),
                Selection::new().select_ids([id]),
                Selection::new().veto_names([name]),
                Selection::new().veto_names([&pin]),
                Selection::new().veto_ids([id]),
            ] {
                // Incompleteness survives even when the next stage has a fresh Run.
                for run in [&cancelled, &active] {
                    let selected = partial.select(&selection, run).unwrap();
                    assert!(selected.is_empty());
                    assert!(!selected.report().completed);
                }
            }
        }
    }

    #[test]
    fn partially_completed_builds_keep_retained_bases_and_selections() {
        let built = fixture();
        let prepared = built.prepared.as_ref().unwrap();
        let first = &built.diagrams[0];
        let omitted = &built.diagrams[1];
        let name = first.name().unwrap();
        let id = first.id().unwrap();
        let omitted_pin = format!("{}@{}", omitted.name().unwrap(), omitted.id().unwrap());
        let options = built
            .options
            .clone()
            .with_zero_color_filter(false)
            .with_named_loop_momentum_basis(
                name,
                first.loop_momentum_basis().loop_edges.iter().copied(),
            )
            .with_named_loop_momentum_basis(
                &omitted_pin,
                omitted.loop_momentum_basis().loop_edges.iter().copied(),
            )
            .with_loop_momentum_basis(
                omitted.id().unwrap(),
                omitted.loop_momentum_basis().loop_edges.iter().copied(),
            );
        let run = Run::default()
            .threads(1)
            .parallel(false)
            .progress(|progress| {
                if progress.stage == Stage::Numerators
                    && progress.completed == BigUint::from(1usize)
                {
                    GenerationControl::Cancel
                } else {
                    GenerationControl::Continue
                }
            });
        let mut partial = prepared.build(&options, &run).unwrap();
        assert_eq!(partial.len(), 1);
        assert!(!partial.report().completed);
        assert_eq!(partial.diagrams[0].id().unwrap(), id);
        assert_eq!(
            partial.diagrams[0].loop_momentum_basis(),
            first.loop_momentum_basis()
        );
        let active = Run::default().threads(1);
        let selected = partial
            .select(
                &Selection::new()
                    .select_names([name, omitted_pin.as_str()])
                    .veto_ids([omitted.id().unwrap()]),
                &active,
            )
            .unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected.diagrams[0].id().unwrap(), id);
        assert!(!selected.report().completed);
        // Cancellation defers absent keys, not invalid bases on retained diagrams.
        partial
            .options
            .named_loop_momentum_bases
            .insert(name.into(), vec![EdgeId(usize::MAX)]);
        assert!(partial.apply_loop_momentum_bases().is_err());
    }

    #[test]
    fn partially_completed_builds_reject_stale_pins() {
        let built = fixture();
        let prepared = built.prepared.as_ref().unwrap();
        let options = built.options.clone().with_zero_color_filter(false);
        let run = Run::default()
            .threads(1)
            .parallel(false)
            .progress(|progress| {
                if progress.stage == Stage::Numerators
                    && progress.completed == BigUint::from(2usize)
                {
                    GenerationControl::Cancel
                } else {
                    GenerationControl::Continue
                }
            });
        let mut partial = prepared.build(&options, &run).unwrap();
        assert_eq!(partial.len(), 2);
        assert!(!partial.report().completed);
        let first = &partial.diagrams[0];
        let second = &partial.diagrams[1];
        assert_ne!(first.id().unwrap(), second.id().unwrap());
        let name = first.name().unwrap().to_owned();
        let actual = first.id().unwrap().to_string();
        let location = format!("{}@{}", second.name().unwrap(), second.id().unwrap());
        let basis = first.loop_momentum_basis().loop_edges.clone();
        let omitted = built.diagrams[2].id().unwrap();
        assert!(partial.diagrams.iter().all(|d| d.id().unwrap() != omitted));
        let targets = [(second.id().unwrap(), vec![location]), (omitted, vec![])];
        let active = Run::default().threads(1);
        for (id, expected_locations) in targets {
            let pin = format!("{name}@{id}");
            for selection in [
                Selection::new().select_names([&pin]),
                Selection::new().veto_names([&pin]),
            ] {
                assert!(matches!(
                    partial.select(&selection, &active),
                    Err(GenerationError::DiagramPinMismatch {
                        actual: found, locations, ..
                    }) if found == actual && locations == expected_locations
                ));
            }
            partial.options.named_loop_momentum_bases.clear();
            partial
                .options
                .named_loop_momentum_bases
                .insert(pin, basis.clone());
            assert!(matches!(
                partial.apply_loop_momentum_bases(),
                Err(GenerationError::DiagramPinMismatch {
                    actual: found, locations, ..
                }) if found == actual && locations == expected_locations
            ));
        }
    }

    #[test]
    fn incomplete_enumeration_defers_names_but_keeps_ids_usable() {
        let case = Case::named("qed_eeaa_scalar_L1");
        let model = Arc::new(case.model());
        let request = case.request(&model);
        let options = case
            .numerators()
            .with_naming(Naming::named())
            .with_zero_color_filter(false);
        let active = Run::default().threads(1);
        let complete = request
            .generate(Arc::clone(&model), &active)
            .unwrap()
            .build(&options, &active)
            .unwrap();
        let interrupted = Run::default()
            .threads(1)
            .parallel(false)
            .progress(|progress| {
                if progress.stage == Stage::Prepare && progress.completed == BigUint::from(12usize)
                {
                    GenerationControl::Cancel
                } else {
                    GenerationControl::Continue
                }
            });
        let prepared = request.generate(model, &interrupted).unwrap();
        assert_eq!(prepared.len(), 12);
        assert!(!prepared.report().completed);
        let mut partial = prepared.build(&options, &active).unwrap();
        assert_eq!(partial.len(), 12);
        assert!(!partial.report().completed);
        let (shifted, original) = partial
            .diagrams
            .iter()
            .find_map(|diagram| {
                complete.diagrams.iter().find_map(|original| {
                    (diagram.id().unwrap() == original.id().unwrap()
                        && diagram.name() != original.name())
                    .then_some((diagram, original))
                })
            })
            .expect("partial canonical sorting must move a name in this fixture");
        let id = shifted.id().unwrap();
        let name = shifted.name().unwrap().to_owned();
        assert!(
            complete
                .diagrams
                .iter()
                .any(|d| d.name() == Some(name.as_str()))
        );
        let pin = format!("{}@{id}", original.name().unwrap());
        for key in [name, pin] {
            let selected = partial
                .select(&Selection::new().select_names([&key]), &active)
                .unwrap();
            assert!(selected.is_empty());
            assert!(!selected.report().completed);
            let vetoed = partial
                .select(&Selection::new().veto_names([&key]), &active)
                .unwrap();
            assert_eq!(vetoed.len(), partial.len());
            assert!(!vetoed.report().completed);
            // Even a retained provisional name must not apply an untrusted basis.
            partial.options.named_loop_momentum_bases.clear();
            partial
                .options
                .named_loop_momentum_bases
                .insert(key, vec![EdgeId(usize::MAX)]);
            partial.apply_loop_momentum_bases().unwrap();
        }
        let selected = partial
            .select(&Selection::new().select_ids([id]), &active)
            .unwrap();
        assert_eq!(selected.len(), 1);
        assert_eq!(selected.diagrams[0].id().unwrap(), id);
        assert!(!selected.report().completed);
        assert!(matches!(
            partial.resolve_name("GL00@invalid"),
            Err(GenerationError::InvalidDiagramPin { .. })
        ));
        partial.options.named_loop_momentum_bases.clear();
        let grouped = partial
            .group(
                &Grouping::UpToSign(GraphGroupingOptions::default()),
                &active,
            )
            .unwrap();
        assert!(grouped.prepared.is_none());
        assert!(!grouped.report().completed);
        let name = grouped.diagrams[0].name().unwrap();
        let selected = grouped
            .select(&Selection::new().select_names([name]), &active)
            .unwrap();
        assert!(selected.is_empty());
        assert!(!selected.report().completed);
    }

    #[test]
    fn canonical_names_are_identical_across_threads_classes_and_grouping() {
        let case = Case::named("qed_eeaa_scalar_L1");
        let model = Arc::new(case.model());
        let request = case.request(&model);
        let mut reference = None;
        let mut reference_basis = None;
        for classes in [Classes::None, Classes::Auto] {
            for threads in [1, 8, 32] {
                let run = Run::default().threads(threads).classes(classes);
                let prepared = request.generate(Arc::clone(&model), &run).unwrap();
                assert!(prepared.diagrams.windows(2).all(
                    |pair| pair[0].compact.canonical_form() <= pair[1].compact.canonical_form()
                ));
                let built = prepared
                    .build(&case.numerators().with_naming(Naming::named()), &run)
                    .unwrap();
                let names = built
                    .diagrams
                    .iter()
                    .map(|d| (d.id().unwrap(), d.name().unwrap().to_owned()))
                    .collect::<BTreeMap<_, _>>();
                if let Some(reference) = &reference {
                    assert_eq!(&names, reference);
                } else {
                    reference = Some(names);
                }
                let first = &built.diagrams[0];
                let id = first.id().unwrap();
                let pin = format!("{}@{id}", first.name().unwrap());
                let basis = first.loop_momentum_basis();
                if let Some(reference_basis) = &reference_basis {
                    assert_eq!(basis, reference_basis);
                } else {
                    reference_basis = Some(basis.clone());
                }
                let routed = prepared
                    .build(
                        &built
                            .options
                            .clone()
                            .with_named_loop_momentum_basis(&pin, basis.loop_edges.iter().copied()),
                        &run,
                    )
                    .unwrap();
                for selection in [
                    Selection::new().select_names([&pin]),
                    Selection::new().select_ids([id]),
                ] {
                    let selected = routed.select(&selection, &run).unwrap();
                    assert_eq!(selected.len(), 1);
                    assert_eq!(selected.diagrams[0].id().unwrap(), id);
                    assert_eq!(selected.diagrams[0].loop_momentum_basis(), basis);
                }
                for grouping in [
                    Grouping::None,
                    Grouping::UpToSign(GraphGroupingOptions::default()),
                ] {
                    let grouped = built.clone().group(&grouping, &run).unwrap();
                    for group in grouped.groups() {
                        let master = &grouped.diagrams[group.master];
                        assert_eq!(
                            master.name(),
                            reference
                                .as_ref()
                                .unwrap()
                                .get(&master.id().unwrap())
                                .map(String::as_str)
                        );
                        for member in &group.members {
                            let source = member.source_identity.as_ref().unwrap();
                            assert_eq!(
                                Some(&source.name),
                                reference.as_ref().unwrap().get(&source.id)
                            );
                        }
                    }
                }
            }
        }
    }
}
