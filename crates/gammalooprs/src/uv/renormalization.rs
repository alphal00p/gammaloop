use std::{fmt, ops::Deref};

use color_eyre::Result;
use idenso::tensor::SymbolicTensor;
use idenso::{CookMode, CookSettings};
use spenso::structure::IndexedStructure;
use symbolica::atom::Atom;

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct RenormalizationStats {
    pub forest_node_count: usize,
}

#[derive(Clone, Debug)]
pub struct RenormalizationPart {
    pub(crate) expression: Atom,
    pub stats: RenormalizationStats,
    // The public expression uses uncooked labels; its producer retains the
    // corresponding cooked interface for subsequent tensor operations.
    structure: IndexedStructure,
}

impl RenormalizationPart {
    pub fn expression(&self) -> &Atom {
        &self.expression
    }

    pub fn into_expression(self) -> Atom {
        self.expression
    }

    pub(crate) fn new(
        expression: Atom,
        structure: IndexedStructure,
        forest_node_count: usize,
    ) -> Self {
        Self {
            expression,
            stats: RenormalizationStats { forest_node_count },
            structure,
        }
    }

    /// Recover the producer's tensor boundary without inferring the assembled sum.
    pub fn cooked_tensor(&self) -> Result<SymbolicTensor<IndexedStructure>> {
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        Ok(SymbolicTensor::from_produced_indexed_parts(
            cooking.try_cook(self.expression.as_view())?,
            self.structure.clone(),
        )?)
    }
}

impl Deref for RenormalizationPart {
    type Target = Atom;

    fn deref(&self) -> &Self::Target {
        &self.expression
    }
}

impl fmt::Display for RenormalizationPart {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        self.expression.fmt(f)
    }
}

impl PartialEq for RenormalizationPart {
    fn eq(&self, other: &Self) -> bool {
        self.expression == other.expression && self.structure == other.structure
    }
}

impl Eq for RenormalizationPart {}

#[cfg(test)]
mod tests {
    use super::RenormalizationPart;
    use crate::initialisation::test_initialise;
    use crate::numerator::aind::Aind;
    use crate::utils::GS;
    use color_eyre::Result;
    use idenso::tensor::SymbolicTensor;
    use idenso::{CookMode, CookSettings, bis, gamma};
    use linnet::half_edge::involution::EdgeIndex;
    use spenso::structure::abstract_index::AbstractIndex;
    use spenso::{chain, mink};
    use symbolica::atom::Atom;
    use symbolica::{function, symbol};

    #[test]
    fn cooked_tensor_recovers_the_producer_open_ports() -> Result<()> {
        test_initialise()?;
        let cooking = CookSettings::indices()
            .with_mode(CookMode::ReversibleEncoding)
            .with_representation_payloads(true, true);
        let start = bis!(4, Atom::from(Aind::Hedge(0, 0)));
        let end = bis!(4, Atom::from(Aind::Hedge(1, 0)));
        // An integration's private contraction, owned by its producer scope.
        let index = mink!(
            4,
            function!(
                AbstractIndex::scope_symbol(),
                Atom::var(symbol!("renormalization_test::retained_scope")),
                Atom::from(Aind::Dummy(2))
            )
        );
        let raw = chain!(start, end, gamma!(index.clone())) * GS.emr_vec(EdgeIndex::from(0), index);
        let source = SymbolicTensor::infer_indexed(cooking.try_cook(raw.as_view())?)?;
        // A vanishing part cannot reveal its ports through its expression.
        for value in [source.clone(), source.with_produced_expression(Atom::Zero)?] {
            let part = RenormalizationPart::new(
                cooking.uncook(value.expression().as_view()),
                value.structure().clone(),
                1,
            );
            let recovered = part.cooked_tensor()?;
            assert_eq!(recovered.structure(), value.structure());
            assert_eq!(recovered.expression(), value.expression());
        }
        Ok(())
    }
}
