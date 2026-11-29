//! Consistency of the version-2 declarations with each other and with the
//! version-1 content they annotate.
//!
//! Name references are resolved while the model is indexed; this module checks
//! what needs the parsed records: conjugation symmetry of particle semantics,
//! vertex roles against loop orders, legs and coupling orders, Laurent blocks
//! against their expressions, index spaces of Lorentz structures, and the
//! group, multiplet and flavour metadata.

use std::collections::{BTreeMap, BTreeSet};

use symbolica::atom::{Atom, AtomCore};
use symbolica::{function, symbol};

use super::declarations::OperatorDefinition;
use super::quantum_number;
use super::{
    FieldKind, GaugeGroupKind, IndexSpace, Model, Multiplet, NativeIndexSpace, OrderKind, Particle,
    VertexRole, VertexRule, export_expression,
};
use crate::{EntityKind, ModelError, ModelValidationError};

impl Model {
    /// Check the version-2 declarations. `operators` are the definitions the
    /// model was built from, whose optional `vertex_rules` lists are checked
    /// against the rules that name each operator.
    pub(super) fn validate_declared_semantics(
        &self,
        operators: &[OperatorDefinition],
    ) -> Result<(), ModelError> {
        self.validate_groups_and_flavour()?;
        for particle in self.particles() {
            self.validate_particle_semantics(particle)?;
        }
        self.validate_multiplets()?;
        self.validate_order_declarations()?;
        for rule in self.vertex_rules() {
            self.validate_vertex_semantics(rule)?;
        }
        self.validate_operator_lists(operators)?;
        self.validate_couplings()?;
        self.validate_index_spaces()?;
        Ok(())
    }

    fn validate_groups_and_flavour(&self) -> Result<(), ModelValidationError> {
        let mut native = None;
        for group in self.gauge_groups() {
            let invalid = |reason: &str| ModelValidationError::GaugeGroup {
                group: group.name.clone(),
                reason: reason.to_owned(),
            };
            if group.name == Multiplet::FLAVOUR {
                return Err(invalid(
                    "the name 'flavour' is reserved for the family index",
                ));
            }
            match (group.kind, group.n) {
                (GaugeGroupKind::Su, Some(n)) if n >= 2 => {}
                (GaugeGroupKind::Su, _) => return Err(invalid("SU(n) needs n >= 2")),
                (GaugeGroupKind::U1, None | Some(1)) => {}
                (GaugeGroupKind::U1, Some(_)) => return Err(invalid("U(1) has n = 1 or no 'n'")),
            }
            if let Some(space) = group.native {
                match space {
                    NativeIndexSpace::Color
                        if group.kind == GaugeGroupKind::Su && group.n == Some(3) => {}
                    NativeIndexSpace::Color => {
                        return Err(invalid(
                            "only an SU(3) group can be the native colour space",
                        ));
                    }
                }
                if native.replace(&group.name).is_some() {
                    return Err(invalid("only one group can be the native colour space"));
                }
            }
        }
        if let Some(flavour) = self.flavour() {
            let invalid = |reason: String| ModelValidationError::Flavour { reason };
            if flavour.families == 0 {
                return Err(invalid("'families' must be at least 1".to_owned()));
            }
            let mut names = BTreeSet::new();
            for matrix in &flavour.matrices {
                if !names.insert(&matrix.name) {
                    return Err(invalid(format!("duplicate matrix '{}'", matrix.name)));
                }
                let shape_ok = matrix.entries.len() == matrix.rows as usize
                    && matrix
                        .entries
                        .iter()
                        .all(|row| row.len() == matrix.cols as usize);
                if !shape_ok {
                    return Err(invalid(format!(
                        "matrix '{}' does not have {} rows of {} entries",
                        matrix.name, matrix.rows, matrix.cols
                    )));
                }
            }
        }
        Ok(())
    }

    /// A declared squared mass `X` (version 2) needs `mass: ZERO` and fixes the
    /// line: the particle's propagator denominator must be `P^2 - X` exactly,
    /// so that the denominator and the mass FeynKit reads cannot disagree.
    fn validate_mass_squared(&self, particle: &Particle) -> Result<(), ModelError> {
        let Some(id) = particle.mass_squared else {
            return Ok(());
        };
        let invalid = |reason: String| ModelValidationError::MassSquared {
            particle: particle.name.clone(),
            reason,
        };
        let mass = self.parameter_by_id(particle.mass)?;
        let zero_mass = mass.name == "ZERO"
            || (mass.nature == super::ParameterNature::Internal
                && mass.expression.as_ref().is_some_and(Atom::is_zero));
        if !zero_mass {
            return Err(invalid(format!(
                "'mass_squared' requires the mass 'ZERO', found '{}'",
                mass.name
            ))
            .into());
        }
        let name = &self.parameter_by_id(id)?.name;
        let squared = Atom::var(symbol!(&format!("UFO::{name}")));
        if let Some((propagator, _)) = self.particle_propagator(particle)? {
            let denominator = &self.propagator_by_id(propagator)?.denominator;
            let momentum = symbol!("UFO::P");
            let arguments = symbol!("feynkit_model::momentum_args___");
            let line = Atom::var(symbol!("feynkit_model::line_momentum"));
            let difference = denominator
                .replace(function!(momentum, arguments).to_pattern())
                .with(line.to_pattern())
                - (line.pow(Atom::num(2)) - &squared);
            if difference.expand() != Atom::Zero {
                return Err(invalid(format!(
                    "the propagator denominator {} is not P^2 - {name}",
                    export_expression(denominator)
                ))
                .into());
            }
        }
        Ok(())
    }

    fn validate_particle_semantics(&self, particle: &Particle) -> Result<(), ModelError> {
        let antiparticle = self.antiparticle(particle)?;
        let mismatch = |property| ModelValidationError::ConjugationMismatch {
            particle: particle.name.clone(),
            antiparticle: antiparticle.name.clone(),
            property,
        };
        if particle.statistics() != antiparticle.statistics() {
            return Err(mismatch("statistics").into());
        }
        if particle.mass_squared != antiparticle.mass_squared {
            return Err(mismatch("squared mass").into());
        }
        self.validate_mass_squared(particle)?;
        let kind = particle.field_kind();
        if antiparticle.field_kind() != kind.conjugate() {
            return Err(mismatch("field kind").into());
        }
        // A source and its conjugate are sources of conjugate fields of the
        // same ghost number; every other conjugate pair has opposite charges.
        let expected_ghost_number = if kind == FieldKind::BrstSource {
            particle.ghost_number
        } else {
            -particle.ghost_number
        };
        if antiparticle.ghost_number != expected_ghost_number {
            return Err(mismatch("ghost number").into());
        }
        let ghost_number_ok = match kind {
            FieldKind::Field | FieldKind::Auxiliary => particle.ghost_number == 0,
            FieldKind::Ghost => particle.ghost_number > 0,
            FieldKind::Antighost => particle.ghost_number < 0,
            FieldKind::BrstSource => true,
        };
        if !ghost_number_ok {
            return Err(ModelValidationError::FieldKindGhostNumber {
                particle: particle.name.clone(),
                field_kind: kind,
                ghost_number: particle.ghost_number,
            }
            .into());
        }
        let invalid_source = |reason: String| ModelValidationError::InvalidSource {
            particle: particle.name.clone(),
            reason,
        };
        if kind == FieldKind::BrstSource && particle.propagating {
            return Err(
                invalid_source("a BRST source must have 'propagating: false'".to_owned()).into(),
            );
        }
        match (kind, particle.source_of) {
            (FieldKind::BrstSource, Some(target)) => {
                let field = self.particle_by_id(target)?;
                if field.is_brst_source() {
                    return Err(invalid_source(format!(
                        "its field '{}' is itself a source",
                        field.name
                    ))
                    .into());
                }
                if particle.statistics() != field.statistics().opposite() {
                    return Err(invalid_source(format!(
                        "a source has the opposite statistics of its field '{}'",
                        field.name
                    ))
                    .into());
                }
                if particle.ghost_number + field.ghost_number != -1 {
                    return Err(invalid_source(format!(
                        "the ghost numbers of a source and its field '{}' add to -1",
                        field.name
                    ))
                    .into());
                }
                // A self-conjugate source (for example that of the ghost, whose
                // antighost has no source) constrains no conjugate field.
                if antiparticle.name != particle.name
                    && antiparticle.source_of != Some(field.antiparticle)
                {
                    return Err(invalid_source(format!(
                        "its antiparticle '{}' must be the source of '{}'",
                        antiparticle.name,
                        self.antiparticle(field)?.name
                    ))
                    .into());
                }
            }
            (FieldKind::BrstSource, None) => {}
            (_, Some(_)) => {
                return Err(invalid_source(
                    "'source_of' requires field_kind 'brst_source'".to_owned(),
                )
                .into());
            }
            (_, None) => {}
        }
        for (group, label) in &particle.representations {
            let invalid = |reason: String| ModelValidationError::Representation {
                particle: particle.name.clone(),
                group: group.clone(),
                reason,
            };
            let declared = self
                .gauge_group(group)
                .map_err(|_| invalid("the group is not declared in 'gauge_groups'".to_owned()))?;
            if declared.kind == GaugeGroupKind::U1 {
                quantum_number::parse_fraction(label).map_err(|error| {
                    invalid(format!("a U(1) label must be an exact charge: {error}"))
                })?;
            }
        }
        if let Some(multiplet) = &particle.multiplet {
            let invalid = |reason: String| ModelValidationError::Multiplet {
                multiplet: multiplet.name.clone(),
                particle: particle.name.clone(),
                reason,
            };
            for (space, component) in &multiplet.components {
                if *component == 0 {
                    return Err(invalid(format!("component '{space}' is 1-based")).into());
                }
                if space == Multiplet::FLAVOUR {
                    if let Some(flavour) = self.flavour()
                        && *component > flavour.families
                    {
                        return Err(invalid(format!(
                            "family {component} exceeds the {} declared families",
                            flavour.families
                        ))
                        .into());
                    }
                } else if self.gauge_group(space).is_err() {
                    return Err(invalid(format!(
                        "component space '{space}' is neither a declared gauge group nor 'flavour'"
                    ))
                    .into());
                }
            }
        }
        Ok(())
    }

    /// Components of one multiplet (particle side and antiparticle side
    /// separately) share everything except their component labels.
    fn validate_multiplets(&self) -> Result<(), ModelValidationError> {
        let mut groups: BTreeMap<(&str, bool), Vec<&Particle>> = BTreeMap::new();
        for particle in self.particles() {
            if let Some(multiplet) = &particle.multiplet {
                groups
                    .entry((multiplet.name.as_str(), particle.is_antiparticle()))
                    .or_default()
                    .push(particle);
            }
        }
        for ((name, _), members) in groups {
            let first = members[0];
            let first_multiplet = first.multiplet.as_ref().expect("grouped by multiplet");
            let mut components = BTreeSet::new();
            for member in members {
                let multiplet = member.multiplet.as_ref().expect("grouped by multiplet");
                let invalid = |reason: &str| ModelValidationError::Multiplet {
                    multiplet: name.to_owned(),
                    particle: member.name.clone(),
                    reason: reason.to_owned(),
                };
                if member.spin != first.spin
                    || member.color != first.color
                    || member.statistics() != first.statistics()
                    || member.ghost_number != first.ghost_number
                    || member.field_kind() != first.field_kind()
                    || member.representations != first.representations
                {
                    return Err(invalid(&format!(
                        "differs from component '{}' in spin, colour, statistics, ghost number, field kind or representations",
                        first.name
                    )));
                }
                if !multiplet
                    .components
                    .keys()
                    .eq(first_multiplet.components.keys())
                {
                    return Err(invalid("components must label the same index spaces"));
                }
                if !components.insert(&multiplet.components) {
                    return Err(invalid("two particles are the same component"));
                }
            }
        }
        Ok(())
    }

    fn validate_order_declarations(&self) -> Result<(), ModelValidationError> {
        for order in self.orders() {
            let invalid = |reason| ModelValidationError::OrderDeclaration {
                order: order.name.clone(),
                kind: order.kind,
                reason,
            };
            match (order.kind, order.role) {
                (OrderKind::Role, None) => return Err(invalid("must name the role it marks")),
                (OrderKind::Role, Some(_)) | (_, None) => {}
                (_, Some(_)) => return Err(invalid("cannot name a role")),
            }
        }
        Ok(())
    }

    fn validate_vertex_semantics(&self, rule: &VertexRule) -> Result<(), ModelError> {
        let particles = rule
            .particles
            .iter()
            .map(|id| self.particle_by_id(*id))
            .collect::<Result<Vec<_>, _>>()?;
        if let Some(declared) = &rule.grassmann_order {
            let odd_legs = particles
                .iter()
                .enumerate()
                .filter(|(_, particle)| particle.is_grassmann_odd())
                .map(|(position, _)| position)
                .collect::<Vec<_>>();
            let mut sorted = declared.clone();
            sorted.sort_unstable();
            if sorted != odd_legs {
                return Err(ModelValidationError::GrassmannOrder {
                    vertex: rule.name.clone(),
                    declared: declared.clone(),
                    odd_legs,
                }
                .into());
            }
        }
        let loop_order_ok = if rule.role.is_tree_level() {
            rule.loop_order == 0
        } else if rule.role.is_counterterm() {
            rule.loop_order >= 1
        } else {
            true
        };
        if !loop_order_ok {
            return Err(ModelValidationError::RoleLoopOrder {
                vertex: rule.name.clone(),
                role: rule.role,
                loop_order: rule.loop_order,
            }
            .into());
        }
        let sources = particles
            .iter()
            .filter(|particle| particle.is_brst_source())
            .count();
        let sources_ok = match rule.role {
            VertexRole::Tree => sources == 0,
            VertexRole::Source => sources >= 1,
            VertexRole::CtSingular | VertexRole::CtFinite | VertexRole::Breaking => true,
        };
        if !sources_ok {
            return Err(ModelValidationError::RoleSourceLegs {
                vertex: rule.name.clone(),
                role: rule.role,
                sources,
            }
            .into());
        }
        let couplings = rule
            .couplings
            .iter()
            .flatten()
            .flatten()
            .map(|id| self.coupling_by_id(*id))
            .collect::<Result<Vec<_>, _>>()?;
        if !rule.role.is_tree()
            && couplings
                .windows(2)
                .any(|pair| pair[0].orders != pair[1].orders)
        {
            return Err(ModelValidationError::MixedCouplingOrders {
                vertex: rule.name.clone(),
                role: rule.role,
            }
            .into());
        }
        for order in self.orders() {
            let expected = match order.kind {
                OrderKind::Coupling => continue,
                OrderKind::LoopCounterterm => rule.loop_order as usize,
                OrderKind::Insertion => usize::from(rule.role == VertexRole::Breaking),
                OrderKind::Source => sources,
                OrderKind::Role => usize::from(Some(rule.role) == order.role),
            };
            // Several orders of one kind share the counted quantity.
            let same_kind = self
                .orders()
                .iter()
                .filter(|other| other.kind == order.kind && other.role == order.role)
                .map(|other| other.name.as_str())
                .collect::<Vec<_>>();
            if same_kind.first() != Some(&order.name.as_str()) {
                continue;
            }
            for coupling in &couplings {
                let actual = same_kind
                    .iter()
                    .filter_map(|name| coupling.orders.get(*name))
                    .sum::<usize>();
                if actual != expected {
                    return Err(ModelValidationError::OrderKindPower {
                        vertex: rule.name.clone(),
                        coupling: coupling.name.clone(),
                        order: same_kind.join("+"),
                        kind: order.kind,
                        expected,
                        actual,
                    }
                    .into());
                }
            }
        }
        if let Some(id) = rule.operator {
            let operator = self.operator_by_id(id)?;
            let mismatch = |reason: String| ModelValidationError::OperatorMismatch {
                vertex: rule.name.clone(),
                operator: operator.name.clone(),
                reason,
            };
            if operator.loop_order != rule.loop_order {
                return Err(mismatch(format!(
                    "loop order {} differs from the operator's {}",
                    rule.loop_order, operator.loop_order
                ))
                .into());
            }
            let role_ok = operator.role == rule.role
                || (operator.role == VertexRole::Tree && rule.role == VertexRole::Source);
            if !role_ok {
                return Err(mismatch(format!(
                    "role {} differs from the operator's {}",
                    rule.role, operator.role
                ))
                .into());
            }
        }
        // The action is Grassmann even with ghost number 0; the breaking
        // insertion has ghost number 1 and is odd. Legs are incoming, so the
        // monomial's ghost number is the sum over the leg particles.
        let ghost_number = particles
            .iter()
            .map(|particle| particle.ghost_number)
            .sum::<i64>();
        let odd_legs = particles
            .iter()
            .filter(|particle| particle.is_grassmann_odd())
            .count();
        let insertion = rule.role == VertexRole::Breaking;
        if ghost_number != i64::from(insertion) || (odd_legs % 2 == 1) != insertion {
            return Err(ModelValidationError::RoleGhostNumber {
                vertex: rule.name.clone(),
                role: rule.role,
                ghost_number,
                odd_legs,
            }
            .into());
        }
        Ok(())
    }

    fn validate_operator_lists(&self, operators: &[OperatorDefinition]) -> Result<(), ModelError> {
        for definition in operators {
            if definition.vertex_rules.is_empty() {
                continue;
            }
            let id = self.operator_id(&definition.name)?;
            let declared = definition
                .vertex_rules
                .iter()
                .map(String::as_str)
                .collect::<BTreeSet<_>>();
            let actual = self
                .operator_vertex_rules(id)
                .map(|vertex| self.vertex_rules()[vertex.index()].name.as_str())
                .collect::<BTreeSet<_>>();
            if let Some(vertex) = declared.symmetric_difference(&actual).next() {
                return Err(ModelValidationError::OperatorMismatch {
                    vertex: (*vertex).to_owned(),
                    operator: definition.name.clone(),
                    reason: "the operator's 'vertex_rules' and the rules naming it differ"
                        .to_owned(),
                }
                .into());
            }
        }
        Ok(())
    }

    fn validate_couplings(&self) -> Result<(), ModelValidationError> {
        let epsilon = self
            .regularization()
            .map(|regularization| regularization.epsilon);
        for coupling in self.couplings() {
            if let Some(laurent) = &coupling.laurent {
                if epsilon.is_some_and(|epsilon| epsilon != laurent.variable()) {
                    return Err(ModelValidationError::LaurentVariable {
                        coupling: coupling.name.clone(),
                        variable: export_expression(&Atom::var(laurent.variable())),
                        reason: "is not the regularization's epsilon",
                    });
                }
                if !laurent.agrees_with(&coupling.expression) {
                    return Err(ModelValidationError::LaurentMismatch {
                        coupling: coupling.name.clone(),
                    });
                }
            } else if let Some(epsilon) = epsilon
                && coupling.expression.contains_symbol(epsilon)
            {
                return Err(ModelValidationError::RegulatorDependence {
                    coupling: coupling.name.clone(),
                    epsilon: export_expression(&Atom::var(epsilon)),
                    reason: "it has no 'laurent' block",
                });
            }
        }
        Ok(())
    }

    fn validate_index_spaces(&self) -> Result<(), ModelValidationError> {
        for structure in self.lorentz_structures() {
            IndexSpace::validate_structure(&structure.structure).map_err(|reason| {
                ModelValidationError::IndexSpace {
                    kind: EntityKind::LorentzStructure,
                    name: structure.name.clone(),
                    reason,
                }
            })?;
        }
        let wrapped =
            |atom: &Atom| IndexSpace::Bar.occurs_in(atom) || IndexSpace::Hat.occurs_in(atom);
        let outside = |kind, name: &str| ModelValidationError::IndexSpace {
            kind,
            name: name.to_owned(),
            reason: "index-space wrappers are defined for Lorentz structures only".to_owned(),
        };
        for propagator in self.propagators() {
            if wrapped(&propagator.numerator) || wrapped(&propagator.denominator) {
                return Err(outside(EntityKind::Propagator, &propagator.name));
            }
        }
        for rule in self.vertex_rules() {
            if rule.color_structures.iter().any(wrapped) {
                return Err(outside(EntityKind::VertexRule, &rule.name));
            }
        }
        Ok(())
    }
}
