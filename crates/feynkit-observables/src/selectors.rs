//! Compiled event selectors shared by global and observable-specific cuts.

use crate::boundaries::{BoundaryMargin, BoundaryQuantity};
use crate::clustering_registry::{ClusteringHandle, CompiledClusteringRegistry};
use crate::events::PreparedEvent;
use crate::quantities;
use crate::quantities::{
    EntrySource, ObservableCoordinateKind, ObservableDefinition, SourcedEntries, ValueDomain,
};
use crate::{
    EntrySelection, ObservableCoordinate, ObservableEntry, ObservableError, ObservableScalar,
    ObservableValueTransform, QuantitiesSettings, Result, SelectorDefinitionSettings,
    SelectorReduction, SelectorSettings,
};
use numerica::domains::rational::Rational;
use serde::Serialize;

#[derive(Debug, Clone, Serialize)]
enum SelectorCriterion {
    Value {
        selection: EntrySelection,
        entry_index: usize,
        reduction: SelectorReduction,
        min: Option<Rational>,
        max: Option<Rational>,
    },
    Discrete {
        selection: EntrySelection,
        entry_index: usize,
        min: Option<isize>,
        max: Option<isize>,
    },
    Count {
        selection: EntrySelection,
        entry_index: usize,
        min: usize,
        max: Option<usize>,
    },
}

impl SelectorCriterion {
    fn passes<Scalar: ObservableScalar>(&self, entries: &[ObservableEntry<Scalar>]) -> bool {
        match self {
            SelectorCriterion::Value {
                selection,
                entry_index,
                reduction,
                min,
                max,
            } => {
                let selected = quantities::apply_entry_selection(entries, *selection, *entry_index);
                if selected.is_empty() {
                    return false;
                }
                match reduction {
                    SelectorReduction::AnyInRange => selected.iter().any(|entry| {
                        matches!(
                            &entry.coordinate,
                            ObservableCoordinate::Continuous(value)
                                if value_in_range(value, min.as_ref(), max.as_ref())
                        )
                    }),
                    SelectorReduction::AllInRange => selected.iter().all(|entry| {
                        matches!(
                            &entry.coordinate,
                            ObservableCoordinate::Continuous(value)
                                if value_in_range(value, min.as_ref(), max.as_ref())
                        )
                    }),
                }
            }
            SelectorCriterion::Discrete {
                selection,
                entry_index,
                min,
                max,
            } => {
                let selected = quantities::apply_entry_selection(entries, *selection, *entry_index);
                if selected.is_empty() {
                    return false;
                }
                selected.iter().all(|entry| {
                    matches!(
                        &entry.coordinate,
                        ObservableCoordinate::Discrete(value)
                            if discrete_value_in_range(*value, *min, *max)
                    )
                })
            }
            SelectorCriterion::Count {
                selection,
                entry_index,
                min,
                max,
            } => {
                let count =
                    quantities::apply_entry_selection(entries, *selection, *entry_index).len();
                count >= *min && max.is_none_or(|max| count <= max)
            }
        }
    }

    /// Add the normalized distances of the selected entries to every sharp bound of a value
    /// range, and flag a nonfinite coordinate of any entry, which the range cannot order.
    /// Discrete and count thresholds have no continuous boundary.
    fn include_margin<Scalar: ObservableScalar>(
        &self,
        evaluated: &SourcedEntries<Scalar>,
        domain: ValueDomain,
        boundary_quantity: impl Fn(EntrySource) -> Option<BoundaryQuantity>,
        margin: &mut BoundaryMargin<Scalar>,
    ) {
        match self {
            SelectorCriterion::Value {
                selection,
                entry_index,
                min,
                max,
                ..
            } => {
                if evaluated.entries.iter().any(|entry| {
                    matches!(&entry.coordinate, ObservableCoordinate::Continuous(value)
                        if !value.is_finite())
                }) {
                    margin.flag_nonfinite_coordinate();
                }
                let (min, max) = (min.as_ref(), max.as_ref());
                // A minimum accepts the bound itself, which therefore belongs above it.
                let sharp_min = min.filter(|min| domain.separates(min.to_f64(), false));
                let sharp_max = max.filter(|max| domain.separates(max.to_f64(), true));
                if sharp_min.is_none() && sharp_max.is_none() {
                    return;
                }
                let scale = Self::margin_scale(min, max, domain);
                let selected = quantities::entry_selection_range(
                    evaluated.entries.len(),
                    *selection,
                    *entry_index,
                );
                for (entry, source) in evaluated.entries[selected.clone()]
                    .iter()
                    .zip(&evaluated.sources[selected])
                {
                    let ObservableCoordinate::Continuous(value) = &entry.coordinate else {
                        continue;
                    };
                    let Some(quantity) = boundary_quantity(*source).filter(|_| value.is_finite())
                    else {
                        continue;
                    };
                    for bound in sharp_min.into_iter().chain(sharp_max) {
                        margin.include(
                            value,
                            &quantity,
                            ObservableValueTransform::Identity,
                            bound.clone(),
                            scale.clone(),
                        );
                    }
                }
            }
            SelectorCriterion::Discrete { .. } | SelectorCriterion::Count { .. } => {}
        }
    }

    /// The normalization of a value range's distances: its width when it has both bounds,
    /// else the attainable extent beyond its single bound, else the magnitude of that bound,
    /// else one.
    fn margin_scale(
        min: Option<&Rational>,
        max: Option<&Rational>,
        domain: ValueDomain,
    ) -> Rational {
        let extent = |bound: &Rational, limit: Option<f64>| {
            limit
                .and_then(|limit| Rational::try_from(limit).ok())
                .map(|limit| (limit - bound).abs())
        };
        let width = match (min, max) {
            (Some(min), Some(max)) => Some((max - min).abs()),
            (Some(min), None) => extent(min, domain.upper()),
            (None, Some(max)) => extent(max, domain.lower()),
            (None, None) => None,
        };
        width
            .filter(|width| !width.is_zero())
            .or_else(|| {
                min.or(max)
                    .map(Rational::abs)
                    .filter(|magnitude| !magnitude.is_zero())
            })
            .unwrap_or_else(|| Rational::from(1))
    }
}

#[derive(Debug, Clone, Serialize)]
pub(crate) struct ConfiguredSelector {
    definition: ObservableDefinition,
    criteria: Vec<SelectorCriterion>,
}

impl ConfiguredSelector {
    pub(crate) fn new(
        settings: &SelectorSettings,
        quantities: &QuantitiesSettings,
        clustering_registry: &mut CompiledClusteringRegistry,
        default_clustered_pdgs: Option<&[isize]>,
    ) -> Result<Self> {
        let quantity = quantities.get(&settings.quantity).ok_or_else(|| {
            ObservableError::InvalidDefinition(format!(
                "Selector references unknown quantity '{}'",
                settings.quantity
            ))
        })?;
        if quantity.moment_basis().is_some() {
            return Err(ObservableError::InvalidDefinition(format!(
                "Selector quantity '{}' computes weighted moments, which cannot select events",
                settings.quantity
            )));
        }

        let definition = ObservableDefinition::from_settings(
            quantity,
            clustering_registry,
            default_clustered_pdgs,
        )?;
        let coordinate_kind = definition.coordinate_kind();

        let criterion = match &settings.selector {
            SelectorDefinitionSettings::ValueRange(selector) => {
                if coordinate_kind != ObservableCoordinateKind::Continuous {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Selector '{}' uses value_range with a discrete quantity '{}'",
                        settings.quantity, settings.quantity
                    )));
                }
                SelectorCriterion::Value {
                    selection: settings.entry_selection,
                    entry_index: settings.entry_index,
                    reduction: selector.reduction,
                    min: configured_bound(selector.min)?,
                    max: configured_bound(selector.max)?,
                }
            }
            SelectorDefinitionSettings::DiscreteRange(selector) => {
                if coordinate_kind != ObservableCoordinateKind::Discrete {
                    return Err(ObservableError::InvalidDefinition(format!(
                        "Selector '{}' uses discrete_range with a continuous quantity '{}'",
                        settings.quantity, settings.quantity
                    )));
                }
                SelectorCriterion::Discrete {
                    selection: settings.entry_selection,
                    entry_index: settings.entry_index,
                    min: selector.min,
                    max: selector.max,
                }
            }
            SelectorDefinitionSettings::CountRange(selector) => SelectorCriterion::Count {
                selection: settings.entry_selection,
                entry_index: settings.entry_index,
                min: selector.min_count,
                max: selector.max_count,
            },
        };

        Ok(Self {
            definition,
            criteria: vec![criterion],
        })
    }

    pub(crate) fn required_clustering_handle(&self) -> Option<ClusteringHandle> {
        self.definition.required_clustering_handle()
    }

    pub(crate) fn passes_event<Scalar: ObservableScalar>(
        &self,
        event: &mut PreparedEvent<'_, Scalar>,
        clustering_registry: &CompiledClusteringRegistry,
    ) -> bool {
        if let Some(clustering_handle) = self.definition.required_clustering_handle() {
            clustering_registry.prepare_event(event, clustering_handle);
        }
        self.passes_entries(&self.definition.process_event(event))
    }

    pub(crate) fn passes_prepared_event<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
    ) -> bool {
        self.passes_entries(&self.definition.process_event(event))
    }

    /// As [`Self::passes_prepared_event`], adding the distances of the event to every sharp
    /// bound to `margin`, whether or not it passes.
    pub(crate) fn passes_with_margin<Scalar: ObservableScalar>(
        &self,
        event: &PreparedEvent<'_, Scalar>,
        margin: &mut BoundaryMargin<Scalar>,
    ) -> bool {
        let evaluated = self.definition.process_event_with_sources(event);
        let domain = self.definition.value_domain();
        for criterion in &self.criteria {
            criterion.include_margin(
                &evaluated,
                domain,
                |source| self.definition.boundary_quantity(event, source),
                margin,
            );
        }
        self.passes_entries(&evaluated.entries)
    }

    fn passes_entries<Scalar: ObservableScalar>(
        &self,
        entries: &[ObservableEntry<Scalar>],
    ) -> bool {
        self.criteria
            .iter()
            .all(|criterion| criterion.passes(entries))
    }
}

fn configured_bound(bound: Option<f64>) -> Result<Option<Rational>> {
    bound.map(Rational::try_from).transpose().map_err(|error| {
        ObservableError::InvalidDefinition(format!("invalid selector bound: {error}"))
    })
}

fn value_in_range<Scalar: ObservableScalar>(
    value: &Scalar,
    min: Option<&Rational>,
    max: Option<&Rational>,
) -> bool {
    if !value.is_finite() {
        return false;
    }
    if let Some(min) = min
        && value < &value.from_rational(min)
    {
        return false;
    }

    if let Some(max) = max {
        value <= &value.from_rational(max)
    } else {
        true
    }
}

fn discrete_value_in_range(value: isize, min: Option<isize>, max: Option<isize>) -> bool {
    if let Some(min) = min
        && value < min
    {
        return false;
    }

    if let Some(max) = max {
        value <= max
    } else {
        true
    }
}
