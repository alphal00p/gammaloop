use crate::{
    algebra::algebraic_traits::RefZero, structure::TensorStructure, tensors::data::DenseTensor,
};

impl<T, S> RefZero for DenseTensor<T, S>
where
    T: RefZero + Clone,
    S: TensorStructure + Clone,
{
    fn ref_zero(&self) -> Self {
        let data = match self.data.first() {
            Some(component) => vec![component.ref_zero(); self.data.len()],
            None => Vec::new(),
        };
        DenseTensor {
            structure: self.structure.clone(),
            data,
        }
    }
}
