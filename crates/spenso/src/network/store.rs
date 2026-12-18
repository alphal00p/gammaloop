#[cfg(feature = "symbolica")]
use std::collections::HashMap;
use std::fmt::Debug;

use serde::{Deserialize, Serialize};
#[cfg(feature = "symbolica")]
use symbolica::atom::{Atom, AtomView};

use crate::structure::slot::AbsInd;

#[cfg(feature = "symbolica")]
use super::ScalarAliases;
#[cfg(feature = "symbolica")]
use super::tags::scalar_store_alias;
use super::{
    graph::{NetworkGraph, ScalarRef},
    profile::{self, Counter, Timer},
};

pub trait TensorScalarStore: Default + TensorScalarStoreMapping {
    /// Tensor indices are local to the current graph and may change during execution.
    fn add_tensor(&mut self, tensor: Self::Tensor) -> usize;
    fn add_scalar(&mut self, scalar: Self::Scalar) -> usize;

    fn get_scalar(&self, index: usize) -> &Self::Scalar;
    fn get_scalar_ref(&self, scalar: ScalarRef) -> &Self::Scalar {
        self.get_scalar(scalar.index())
    }
    fn get_tensor(&self, index: usize) -> &Self::Tensor;

    fn n_tensors(&self) -> usize;
    fn n_scalars(&self) -> usize;
    fn extend(&mut self, other: Self);

    /// Keep the specified payloads in the given order, moving each value once.
    /// Indices must be unique and in bounds. Parser construction uses this to
    /// discard evaluated scalar temporaries without cloning tensor payloads.
    fn retain_in_order(self, tensors: &[usize], scalars: &[usize]) -> Self;
}

#[doc(hidden)]
pub trait NetworkStoreAccess {
    type Tensor;
    type Scalar;

    fn tensor(&self, index: usize) -> &Self::Tensor;
    fn scalar(&self, index: usize) -> &Self::Scalar;
    fn scalar_ref(&self, scalar: ScalarRef) -> &Self::Scalar {
        self.scalar(scalar.index())
    }
    fn push_tensor(&mut self, tensor: Self::Tensor) -> usize;
    fn push_scalar(&mut self, scalar: Self::Scalar) -> usize;

    /// Drop unused tensors after installing a complete execution wave.
    /// The graph must include every pending reference to this store.
    fn retain_graph_tensors<K: Debug, FK: Debug, Aind: AbsInd>(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
    );
}

pub trait TensorScalarStoreMapping: Sized {
    type Tensor;

    type Scalar;
    type Store<T, S>: TensorScalarStoreMapping<Tensor = T, Scalar = S>;
    fn iter_scalars(&self) -> impl Iterator<Item = &Self::Scalar>;

    fn iter_tensors(&self) -> impl Iterator<Item = &Self::Tensor>;
    fn iter_scalars_mut(&mut self) -> impl Iterator<Item = &mut Self::Scalar>;
    fn iter_tensors_mut(&mut self) -> impl Iterator<Item = &mut Self::Tensor>;
    fn map<U, V>(
        self,
        scalar_map: impl FnMut(Self::Scalar) -> U,
        tensor_map: impl FnMut(Self::Tensor) -> V,
    ) -> Self::Store<V, U>;

    // fn map_self(
    //     self,
    //     scalar_map: impl FnMut(Self::Scalar) -> Self::Scalar,
    //     tensor_map: impl FnMut(Self::Tensor) -> Self::Tensor,
    // ) -> Self;

    fn map_result<U, V, Er>(
        self,
        scalar_map: impl FnMut(Self::Scalar) -> Result<U, Er>,
        tensor_map: impl FnMut(Self::Tensor) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er>;

    // fn map_result_self<Er>(
    //     self,
    //     scalar_map: impl FnMut(Self::Scalar) -> Result<Self::Scalar, Er>,
    //     tensor_map: impl FnMut(Self::Tensor) -> Result<Self::Tensor, Er>,
    // ) -> Result<Self, Er>;

    fn map_ref<'a, U, V>(
        &'a self,
        scalar_map: impl FnMut(&'a Self::Scalar) -> U,
        tensor_map: impl FnMut(&'a Self::Tensor) -> V,
    ) -> Self::Store<V, U>;

    // fn map_ref_self(
    //     &self,
    //     scalar_map: impl FnMut(&Self::Scalar) -> Self::Scalar,
    //     tensor_map: impl FnMut(&Self::Tensor) -> Self::Tensor,
    // ) -> Self;

    fn map_ref_enumerate<U, V>(
        &self,
        scalar_map: impl FnMut((usize, &Self::Scalar)) -> U,
        tensor_map: impl FnMut((usize, &Self::Tensor)) -> V,
    ) -> Self::Store<V, U>;

    // fn map_ref_enumerate_self(
    //     &self,
    //     scalar_map: impl FnMut((usize, &Self::Scalar)) -> Self::Scalar,
    //     tensor_map: impl FnMut((usize, &Self::Tensor)) -> Self::Tensor,
    // ) -> Self;

    fn map_ref_result<U, V, Er>(
        &self,
        scalar_map: impl FnMut(&Self::Scalar) -> Result<U, Er>,
        tensor_map: impl FnMut(&Self::Tensor) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er>;

    // fn map_ref_result_self<Er>(
    //     &self,
    //     scalar_map: impl FnMut(&Self::Scalar) -> Result<Self::Scalar, Er>,
    //     tensor_map: impl FnMut(&Self::Tensor) -> Result<Self::Tensor, Er>,
    // ) -> Result<Self::Store<V, U>, Er>;

    fn map_ref_result_enumerate<U, V, Er>(
        &self,
        scalar_map: impl FnMut((usize, &Self::Scalar)) -> Result<U, Er>,
        tensor_map: impl FnMut((usize, &Self::Tensor)) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er>;

    fn map_ref_mut<U, V>(
        &mut self,
        scalar_map: impl FnMut(&mut Self::Scalar) -> U,
        tensor_map: impl FnMut(&mut Self::Tensor) -> V,
    ) -> Self::Store<V, U>;

    fn map_ref_mut_enumerate<U, V>(
        &mut self,
        scalar_map: impl FnMut((usize, &mut Self::Scalar)) -> U,
        tensor_map: impl FnMut((usize, &mut Self::Tensor)) -> V,
    ) -> Self::Store<V, U>;
    fn map_ref_mut_result<U, V, Er>(
        &mut self,
        scalar_map: impl FnMut(&mut Self::Scalar) -> Result<U, Er>,
        tensor_map: impl FnMut(&mut Self::Tensor) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er>;

    fn map_ref_mut_result_enumerate<U, V, Er>(
        &mut self,
        scalar_map: impl FnMut((usize, &mut Self::Scalar)) -> Result<U, Er>,
        tensor_map: impl FnMut((usize, &mut Self::Tensor)) -> Result<V, Er>,
    ) -> Result<Self::Store<V, U>, Er>;
}

#[derive(
    Debug,
    Clone,
    Serialize,
    Deserialize,
    bincode_trait_derive::Encode,
    bincode_trait_derive::Decode,
    PartialEq,
    Eq,
)]
pub struct NetworkStore<T, S> {
    pub tensors: Vec<T>,
    // pub params: AHashSet<Atom>,
    pub scalar: Vec<S>,
    pub scalar_aliases: Vec<Option<S>>,
}

#[doc(hidden)]
pub struct NetworkStoreOverlay<'a, T, S> {
    base_tensors: &'a [T],
    base_scalars: &'a [S],
    base_scalar_aliases: &'a [Option<S>],
    pub tensors: Vec<T>,
    pub scalar: Vec<S>,
    pub scalar_aliases: Vec<Option<S>>,
}

impl<'a, T, S> NetworkStoreOverlay<'a, T, S> {
    pub fn new(base: &'a NetworkStore<T, S>) -> Self {
        Self {
            base_tensors: &base.tensors,
            base_scalars: &base.scalar,
            base_scalar_aliases: &base.scalar_aliases,
            tensors: Vec::new(),
            scalar: Vec::new(),
            scalar_aliases: Vec::new(),
        }
    }

    pub fn into_additions(self) -> (Vec<T>, Vec<S>, Vec<Option<S>>) {
        (self.tensors, self.scalar, self.scalar_aliases)
    }
}

impl<T, S> Default for NetworkStore<T, S> {
    fn default() -> Self {
        NetworkStore {
            tensors: vec![],
            scalar: vec![],
            scalar_aliases: vec![],
        }
    }
}

impl<T, S> NetworkStoreAccess for NetworkStore<T, S> {
    type Tensor = T;
    type Scalar = S;

    fn tensor(&self, index: usize) -> &Self::Tensor {
        &self.tensors[index]
    }

    fn scalar(&self, index: usize) -> &Self::Scalar {
        &self.scalar[index]
    }

    fn scalar_ref(&self, scalar: ScalarRef) -> &Self::Scalar {
        match scalar {
            ScalarRef::Store(index) => &self.scalar[index],
            ScalarRef::Alias(index) => self
                .scalar_aliases
                .get(index)
                .and_then(Option::as_ref)
                .unwrap_or(&self.scalar[index]),
        }
    }

    fn push_tensor(&mut self, tensor: Self::Tensor) -> usize {
        let index = self.tensors.len();
        self.tensors.push(tensor);
        index
    }

    fn push_scalar(&mut self, scalar: Self::Scalar) -> usize {
        let index = self.scalar.len();
        self.scalar.push(scalar);
        self.scalar_aliases.push(None);
        index
    }

    fn retain_graph_tensors<K: Debug, FK: Debug, Aind: AbsInd>(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
    ) {
        if self.tensors.is_empty() {
            return;
        }
        // MAX marks an unreferenced slot, never a graph index. Mark every
        // reference, including shared IDs, before moving any tensor.
        let mut indices = vec![usize::MAX; self.tensors.len()];
        graph.map_tensor_refs(|index| {
            indices[index] = index;
            index
        });
        let mut retained = 0;
        let mut old_indices = indices.iter_mut();
        self.tensors.retain(|_| {
            let index = old_indices.next().unwrap();
            if *index == usize::MAX {
                return false;
            }
            *index = retained;
            retained += 1;
            true
        });
        graph.map_tensor_refs(|index| indices[index]);
    }
}

impl<T, S> NetworkStoreAccess for NetworkStoreOverlay<'_, T, S> {
    type Tensor = T;
    type Scalar = S;

    fn tensor(&self, index: usize) -> &Self::Tensor {
        if index < self.base_tensors.len() {
            &self.base_tensors[index]
        } else {
            &self.tensors[index - self.base_tensors.len()]
        }
    }

    fn scalar(&self, index: usize) -> &Self::Scalar {
        if index < self.base_scalars.len() {
            &self.base_scalars[index]
        } else {
            &self.scalar[index - self.base_scalars.len()]
        }
    }

    fn scalar_ref(&self, scalar: ScalarRef) -> &Self::Scalar {
        let index = scalar.index();
        match scalar {
            ScalarRef::Store(_) => self.scalar(index),
            ScalarRef::Alias(_) => {
                if index < self.base_scalars.len() {
                    self.base_scalar_aliases
                        .get(index)
                        .and_then(Option::as_ref)
                        .unwrap_or(&self.base_scalars[index])
                } else {
                    let local = index - self.base_scalars.len();
                    self.scalar_aliases
                        .get(local)
                        .and_then(Option::as_ref)
                        .unwrap_or(&self.scalar[local])
                }
            }
        }
    }

    fn push_tensor(&mut self, tensor: Self::Tensor) -> usize {
        let index = self.base_tensors.len() + self.tensors.len();
        self.tensors.push(tensor);
        index
    }

    fn push_scalar(&mut self, scalar: Self::Scalar) -> usize {
        let index = self.base_scalars.len() + self.scalar.len();
        self.scalar.push(scalar);
        self.scalar_aliases.push(None);
        index
    }

    fn retain_graph_tensors<K: Debug, FK: Debug, Aind: AbsInd>(
        &mut self,
        _graph: &mut NetworkGraph<K, FK, Aind>,
    ) {
        // Workers borrow the shared base and can hold references outside their
        // operation graph. Reclamation belongs to the joined, merged wave.
    }
}

/// Tensors whose symbolic components can be replaced in place.
///
/// [`AliasingStore`] uses this to store oversized components of intermediate
/// contraction results once, as scalar aliases.
#[cfg(feature = "symbolica")]
pub trait AliasTensorComponents {
    /// Whether the stored components together occupy at least `min_bytes`.
    /// Implementations stop counting once the bound is reached.
    fn components_reach_bytes(&self, min_bytes: usize) -> bool;

    /// Visits every stored component in flat-index order, so that callers
    /// assigning handles in visiting order number them deterministically.
    fn for_each_component_mut(&mut self, visit: impl FnMut(&mut Atom));
}

/// A [`NetworkStore`] which stores oversized components of every tensor it
/// receives as scalar aliases.
///
/// Contraction copies each component of an intermediate tensor into every
/// result component it contributes to, so nested contractions of factorized
/// sums grow geometrically as trees. This store keeps such a component once,
/// as a scalar definition, and puts `coefficient * scalar_store_alias(index)`
/// in the tensor instead, which turns the result into an exact DAG. Equal
/// components share one definition, and a component and its negation share
/// it with opposite signs, so that exact cancellations survive aliasing.
///
/// Tensors smaller than `min_tensor_bytes` are stored unchanged, as are
/// components smaller than `min_component_bytes`, components which are not
/// sums, products or powers, and components rejected by `should_alias`. The
/// same bounds apply to the definition left after splitting off the numeric
/// coefficient.
#[cfg(feature = "symbolica")]
#[doc(hidden)]
pub struct AliasingStore<T, F> {
    store: NetworkStore<T, Atom>,
    aliases: ScalarAliases,
    /// Alias index of every aliased definition, keyed by that definition.
    definitions: HashMap<Atom, usize>,
    min_tensor_bytes: usize,
    min_component_bytes: usize,
    should_alias: F,
}

#[cfg(feature = "symbolica")]
impl<T, F: FnMut(&Atom) -> bool> AliasingStore<T, F> {
    /// Wraps `store`, whose existing aliases `aliases` records. Components
    /// equal to an existing alias definition reuse that alias.
    pub fn new(
        store: NetworkStore<T, Atom>,
        aliases: ScalarAliases,
        min_tensor_bytes: usize,
        min_component_bytes: usize,
        should_alias: F,
    ) -> Self {
        let definitions = aliases
            .aliased_indices()
            .map(|index| (store.scalar[index].clone(), index))
            .collect();
        Self {
            store,
            aliases,
            definitions,
            min_tensor_bytes,
            min_component_bytes,
            should_alias,
        }
    }

    /// Returns the store and its aliases, including the component aliases.
    pub fn into_parts(self) -> (NetworkStore<T, Atom>, ScalarAliases) {
        (self.store, self.aliases)
    }

    fn alias_component(&mut self, component: &mut Atom) {
        if !is_aliasable_compound(component.as_view(), self.min_component_bytes)
            || !(self.should_alias)(component)
        {
            return;
        }
        let (coefficient, definition) = split_numeric_prefix(component.as_view());
        // A large coefficient of a small expression or of an alias handle
        // would leave a trivial wrapper as the definition.
        if !is_aliasable_compound(definition.as_view(), self.min_component_bytes) {
            return;
        }
        let index = match self.definitions.get(&definition) {
            Some(index) => *index,
            None => {
                let index = self.store.scalar.len();
                self.aliases.observe_alias_at(index, &definition);
                self.store.scalar.push(definition.clone());
                self.store
                    .scalar_aliases
                    .resize_with(index, Default::default);
                self.store
                    .scalar_aliases
                    .push(Some(scalar_store_alias(index)));
                self.definitions.insert(definition, index);
                index
            }
        };
        *component = coefficient * scalar_store_alias(index);
    }
}

/// Whether `atom` is a sum, product or power of at least `min_bytes`, which
/// is worth storing once as an alias definition.
#[cfg(feature = "symbolica")]
pub fn is_aliasable_compound(atom: AtomView<'_>, min_bytes: usize) -> bool {
    matches!(atom, AtomView::Add(_) | AtomView::Mul(_) | AtomView::Pow(_))
        && atom.get_byte_size() >= min_bytes
}

/// Splits `atom` into a numeric coefficient and a remainder whose leading term
/// has a positive sign, so that `c * e` and `-c * e` share the remainder `e`.
#[cfg(feature = "symbolica")]
pub fn split_numeric_prefix(atom: AtomView<'_>) -> (Atom, Atom) {
    let (mut coefficient, core) = match atom {
        AtomView::Mul(product) => {
            let mut coefficient = Atom::num(1);
            let mut factors = Vec::with_capacity(product.get_nargs());
            for factor in product.iter() {
                if let AtomView::Num(_) = factor {
                    coefficient *= factor.to_owned();
                } else {
                    factors.push(factor);
                }
            }
            match factors.as_slice() {
                [factor] => (coefficient, factor.to_owned()),
                _ => (coefficient, Atom::mul_many(&factors)),
            }
        }
        _ => (Atom::num(1), atom.to_owned()),
    };
    let is_negative_number = |view: AtomView<'_>| matches!(view, AtomView::Num(number) if number.get_coeff_view().to_owned().is_negative());
    if let AtomView::Add(sum) = core.as_view()
        && sum.iter().next().is_some_and(|term| match term {
            AtomView::Mul(product) => product.iter().any(is_negative_number),
            _ => is_negative_number(term),
        })
    {
        // Negating every term keeps the order of a sum, whose terms are
        // sorted independently of their coefficients.
        let negated = Atom::add_many(sum.iter().map(|term| -term).collect::<Vec<_>>());
        coefficient = -coefficient;
        return (coefficient, negated);
    }
    (coefficient, core)
}

#[cfg(feature = "symbolica")]
impl<T: AliasTensorComponents, F: FnMut(&Atom) -> bool> NetworkStoreAccess for AliasingStore<T, F> {
    type Tensor = T;
    type Scalar = Atom;

    fn tensor(&self, index: usize) -> &T {
        self.store.tensor(index)
    }

    fn scalar(&self, index: usize) -> &Atom {
        self.store.scalar(index)
    }

    fn scalar_ref(&self, scalar: ScalarRef) -> &Atom {
        self.store.scalar_ref(scalar)
    }

    fn push_tensor(&mut self, mut tensor: T) -> usize {
        // Small tensors, including every tensor of most networks, stay
        // untouched without visiting their components twice.
        if tensor.components_reach_bytes(self.min_tensor_bytes) {
            tensor.for_each_component_mut(|component| self.alias_component(component));
        }
        self.store.push_tensor(tensor)
    }

    fn push_scalar(&mut self, scalar: Atom) -> usize {
        self.store.push_scalar(scalar)
    }

    fn retain_graph_tensors<K: Debug, FK: Debug, Aind: AbsInd>(
        &mut self,
        graph: &mut NetworkGraph<K, FK, Aind>,
    ) {
        self.store.retain_graph_tensors(graph);
    }
}

impl<T, S> TensorScalarStore for NetworkStore<T, S> {
    fn retain_in_order(self, tensors: &[usize], scalars: &[usize]) -> Self {
        let mut source_tensors = self.tensors.into_iter().map(Some).collect::<Vec<_>>();
        let mut source_scalars = self.scalar.into_iter().map(Some).collect::<Vec<_>>();
        let mut source_aliases = self.scalar_aliases;
        Self {
            tensors: tensors
                .iter()
                .map(|&index| {
                    source_tensors[index]
                        .take()
                        .expect("unique retained tensor")
                })
                .collect(),
            scalar: scalars
                .iter()
                .map(|&index| {
                    source_scalars[index]
                        .take()
                        .expect("unique retained scalar")
                })
                .collect(),
            scalar_aliases: scalars
                .iter()
                .map(|&index| source_aliases[index].take())
                .collect(),
        }
    }

    fn n_tensors(&self) -> usize {
        self.tensors.len()
    }

    fn n_scalars(&self) -> usize {
        self.scalar.len()
    }

    fn extend(&mut self, other: Self) {
        let _span = profile::span(Timer::StoreExtend);
        profile::bump(Counter::StoreExtend, 1);
        self.tensors.extend(other.tensors);
        self.scalar.extend(other.scalar);
        self.scalar_aliases.extend(other.scalar_aliases);
    }

    fn add_scalar(&mut self, scalar: Self::Scalar) -> usize {
        let id = self.scalar.len();
        self.scalar.push(scalar);
        self.scalar_aliases.push(None);
        id
    }

    fn add_tensor(&mut self, tensor: Self::Tensor) -> usize {
        let id = self.tensors.len();
        self.tensors.push(tensor);
        id
    }

    fn get_scalar(&self, index: usize) -> &Self::Scalar {
        &self.scalar[index]
    }

    fn get_scalar_ref(&self, scalar: ScalarRef) -> &Self::Scalar {
        match scalar {
            ScalarRef::Store(index) => &self.scalar[index],
            ScalarRef::Alias(index) => self
                .scalar_aliases
                .get(index)
                .and_then(Option::as_ref)
                .unwrap_or(&self.scalar[index]),
        }
    }

    fn get_tensor(&self, index: usize) -> &Self::Tensor {
        &self.tensors[index]
    }
}

impl<T, S> TensorScalarStoreMapping for NetworkStore<T, S> {
    type Store<U, V> = NetworkStore<U, V>;
    type Scalar = S;
    type Tensor = T;

    fn iter_scalars(&self) -> impl Iterator<Item = &Self::Scalar> {
        self.scalar.iter()
    }

    fn iter_tensors(&self) -> impl Iterator<Item = &Self::Tensor> {
        self.tensors.iter()
    }

    fn iter_scalars_mut(&mut self) -> impl Iterator<Item = &mut Self::Scalar> {
        self.scalar.iter_mut()
    }

    fn iter_tensors_mut(&mut self) -> impl Iterator<Item = &mut Self::Tensor> {
        self.tensors.iter_mut()
    }

    fn map<U, V>(
        self,
        mut scalar_map: impl FnMut(S) -> U,
        tensor_map: impl FnMut(T) -> V,
    ) -> NetworkStore<V, U> {
        NetworkStore {
            tensors: self.tensors.into_iter().map(tensor_map).collect(),
            scalar: self.scalar.into_iter().map(&mut scalar_map).collect(),
            scalar_aliases: self
                .scalar_aliases
                .into_iter()
                .map(|alias| alias.map(&mut scalar_map))
                .collect(),
        }
    }

    fn map_result<U, V, Er>(
        self,
        mut scalar_map: impl FnMut(S) -> Result<U, Er>,
        tensor_map: impl FnMut(T) -> Result<V, Er>,
    ) -> Result<NetworkStore<V, U>, Er> {
        Ok(NetworkStore {
            tensors: self
                .tensors
                .into_iter()
                .map(tensor_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar: self
                .scalar
                .into_iter()
                .map(&mut scalar_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar_aliases: self
                .scalar_aliases
                .into_iter()
                .map(|alias| alias.map(&mut scalar_map).transpose())
                .collect::<Result<Vec<_>, Er>>()?,
        })
    }

    fn map_ref<'a, U, V>(
        &'a self,
        mut scalar_map: impl FnMut(&'a S) -> U,
        tensor_map: impl FnMut(&'a T) -> V,
    ) -> NetworkStore<V, U> {
        NetworkStore {
            tensors: self.tensors.iter().map(tensor_map).collect(),
            scalar: self.scalar.iter().map(&mut scalar_map).collect(),
            scalar_aliases: self
                .scalar_aliases
                .iter()
                .map(|alias| alias.as_ref().map(&mut scalar_map))
                .collect(),
        }
    }

    fn map_ref_enumerate<U, V>(
        &self,
        mut scalar_map: impl FnMut((usize, &S)) -> U,
        tensor_map: impl FnMut((usize, &T)) -> V,
    ) -> NetworkStore<V, U> {
        NetworkStore {
            tensors: self.tensors.iter().enumerate().map(tensor_map).collect(),
            scalar: self
                .scalar
                .iter()
                .enumerate()
                .map(&mut scalar_map)
                .collect(),
            scalar_aliases: self
                .scalar_aliases
                .iter()
                .enumerate()
                .map(|(index, alias)| alias.as_ref().map(|scalar| scalar_map((index, scalar))))
                .collect(),
        }
    }

    fn map_ref_result<U, V, Er>(
        &self,
        mut scalar_map: impl FnMut(&S) -> Result<U, Er>,
        tensor_map: impl FnMut(&T) -> Result<V, Er>,
    ) -> Result<NetworkStore<V, U>, Er> {
        Ok(NetworkStore {
            tensors: self
                .tensors
                .iter()
                .map(tensor_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar: self
                .scalar
                .iter()
                .map(&mut scalar_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar_aliases: self
                .scalar_aliases
                .iter()
                .map(|alias| alias.as_ref().map(&mut scalar_map).transpose())
                .collect::<Result<Vec<_>, Er>>()?,
        })
    }

    fn map_ref_result_enumerate<U, V, Er>(
        &self,
        mut scalar_map: impl FnMut((usize, &S)) -> Result<U, Er>,
        tensor_map: impl FnMut((usize, &T)) -> Result<V, Er>,
    ) -> Result<NetworkStore<V, U>, Er> {
        Ok(NetworkStore {
            tensors: self
                .tensors
                .iter()
                .enumerate()
                .map(tensor_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar: self
                .scalar
                .iter()
                .enumerate()
                .map(&mut scalar_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar_aliases: self
                .scalar_aliases
                .iter()
                .enumerate()
                .map(|(index, alias)| {
                    alias
                        .as_ref()
                        .map(|scalar| scalar_map((index, scalar)))
                        .transpose()
                })
                .collect::<Result<Vec<_>, Er>>()?,
        })
    }

    fn map_ref_mut<U, V>(
        &mut self,
        mut scalar_map: impl FnMut(&mut S) -> U,
        tensor_map: impl FnMut(&mut T) -> V,
    ) -> NetworkStore<V, U> {
        NetworkStore {
            tensors: self.tensors.iter_mut().map(tensor_map).collect(),
            scalar: self.scalar.iter_mut().map(&mut scalar_map).collect(),
            scalar_aliases: self
                .scalar_aliases
                .iter_mut()
                .map(|alias| alias.as_mut().map(&mut scalar_map))
                .collect(),
        }
    }

    fn map_ref_mut_enumerate<U, V>(
        &mut self,
        mut scalar_map: impl FnMut((usize, &mut S)) -> U,
        tensor_map: impl FnMut((usize, &mut T)) -> V,
    ) -> NetworkStore<V, U> {
        NetworkStore {
            tensors: self
                .tensors
                .iter_mut()
                .enumerate()
                .map(tensor_map)
                .collect(),
            scalar: self
                .scalar
                .iter_mut()
                .enumerate()
                .map(&mut scalar_map)
                .collect(),
            scalar_aliases: self
                .scalar_aliases
                .iter_mut()
                .enumerate()
                .map(|(index, alias)| alias.as_mut().map(|scalar| scalar_map((index, scalar))))
                .collect(),
        }
    }

    fn map_ref_mut_result<U, V, Er>(
        &mut self,
        mut scalar_map: impl FnMut(&mut S) -> Result<U, Er>,
        tensor_map: impl FnMut(&mut T) -> Result<V, Er>,
    ) -> Result<NetworkStore<V, U>, Er> {
        Ok(NetworkStore {
            tensors: self
                .tensors
                .iter_mut()
                .map(tensor_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar: self
                .scalar
                .iter_mut()
                .map(&mut scalar_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar_aliases: self
                .scalar_aliases
                .iter_mut()
                .map(|alias| alias.as_mut().map(&mut scalar_map).transpose())
                .collect::<Result<Vec<_>, Er>>()?,
        })
    }

    fn map_ref_mut_result_enumerate<U, V, Er>(
        &mut self,
        mut scalar_map: impl FnMut((usize, &mut S)) -> Result<U, Er>,
        tensor_map: impl FnMut((usize, &mut T)) -> Result<V, Er>,
    ) -> Result<NetworkStore<V, U>, Er> {
        Ok(NetworkStore {
            tensors: self
                .tensors
                .iter_mut()
                .enumerate()
                .map(tensor_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar: self
                .scalar
                .iter_mut()
                .enumerate()
                .map(&mut scalar_map)
                .collect::<Result<Vec<_>, Er>>()?,
            scalar_aliases: self
                .scalar_aliases
                .iter_mut()
                .enumerate()
                .map(|(index, alias)| {
                    alias
                        .as_mut()
                        .map(|scalar| scalar_map((index, scalar)))
                        .transpose()
                })
                .collect::<Result<Vec<_>, Er>>()?,
        })
    }
}

#[cfg(test)]
mod tests {
    use std::{collections::BTreeSet, sync::Mutex};

    use linnet::half_edge::{builder::HedgeGraphBuilder, involution::Flow};

    use crate::{
        network::graph::{NetworkEdge, NetworkLeaf, NetworkNode, ScaledTensorRef},
        structure::{CanonicalLayout, Canonicalized},
    };

    use super::{
        NetworkGraph, NetworkStore, NetworkStoreAccess, NetworkStoreOverlay, ScalarRef,
        TensorScalarStore,
    };

    #[cfg(feature = "symbolica")]
    use symbolica::atom::{Atom, AtomCore, AtomView};
    #[cfg(feature = "symbolica")]
    use symbolica::parse;

    #[cfg(feature = "symbolica")]
    use crate::network::ScalarAliases;
    #[cfg(feature = "symbolica")]
    use crate::network::tags::scalar_store_alias;
    #[cfg(feature = "symbolica")]
    use crate::structure::OrderedStructure;
    #[cfg(feature = "symbolica")]
    use crate::structure::representation::{Euclidean, RepName};
    #[cfg(feature = "symbolica")]
    use crate::tensors::data::{DataTensor, DenseTensor};
    #[cfg(feature = "symbolica")]
    use crate::tensors::parametric::ParamTensor;

    #[cfg(feature = "symbolica")]
    use super::{AliasingStore, is_aliasable_compound};

    #[test]
    fn ordered_retention_moves_payloads_and_keeps_scalar_alias_pairs() {
        let store = NetworkStore {
            tensors: (0..4).map(Mutex::new).collect(),
            scalar: vec![11, 13, 17],
            scalar_aliases: vec![Some(19), None, Some(23)],
        };
        let retained = store.retain_in_order(&[3, 1], &[2, 0]);
        assert_eq!(*retained.tensors[0].lock().unwrap(), 3);
        assert_eq!(*retained.tensors[1].lock().unwrap(), 1);
        assert_eq!(retained.scalar, [17, 11]);
        assert_eq!(retained.scalar_aliases, [Some(23), Some(19)]);
        let empty = retained.retain_in_order(&[], &[]);
        assert!(empty.tensors.is_empty());
        assert!(empty.scalar.is_empty());
        assert!(empty.scalar_aliases.is_empty());
    }

    #[test]
    fn tensor_retention_moves_shared_payloads_and_preserves_every_leaf_variant() {
        let library = NetworkLeaf::LibraryKey {
            key: Canonicalized::from_parts(7i8, CanonicalLayout::identity(0)),
            _aind: std::marker::PhantomData,
        };
        let mut builder = HedgeGraphBuilder::new();
        for leaf in [
            NetworkLeaf::LocalTensor(2),
            NetworkLeaf::TensorSum(vec![2, 5, 2]),
            NetworkLeaf::ScaledTensor(ScaledTensorRef::scaled_ref(8, ScalarRef::Alias(0))),
            NetworkLeaf::ScaledTensorSum(vec![
                ScaledTensorRef::tensor(5),
                ScaledTensorRef::scaled(8, 1),
            ]),
            NetworkLeaf::Scalar(ScalarRef::Alias(0)),
            library,
        ] {
            let node = builder.add_node(NetworkNode::Leaf(leaf));
            builder.add_external_edge(node, NetworkEdge::Head, true, Flow::Source);
        }
        let mut graph: NetworkGraph<i8, i8> = builder.into();
        // Mutex deliberately has no Clone implementation: compaction must move payloads.
        let mut store = NetworkStore {
            tensors: (0..10).map(Mutex::new).collect(),
            scalar: vec![11, 13],
            scalar_aliases: vec![Some(17), None],
        };
        let expected = graph.clone();
        for _ in 0..2 {
            store.retain_graph_tensors(&mut graph);
            assert_eq!(
                graph
                    .graph
                    .iter_nodes()
                    .map(|(node, _, _)| node)
                    .collect::<BTreeSet<_>>(),
                expected
                    .graph
                    .iter_nodes()
                    .map(|(node, _, _)| node)
                    .collect::<BTreeSet<_>>(),
            );
            for (node, _, data) in graph.graph.iter_nodes() {
                let NetworkNode::Leaf(leaf) = data else {
                    panic!("expected leaf")
                };
                let mut resolved = leaf.clone();
                resolved.map_tensor_refs(|index| *store.tensor(index).lock().unwrap());
                assert_eq!(NetworkNode::Leaf(resolved), expected.graph[node]);
            }
            assert_eq!(store.scalar(0), &11);
            assert_eq!(store.scalar(1), &13);
            assert_eq!(store.scalar_ref(ScalarRef::Alias(0)), &17);
        }
        let mut scalar_graph: NetworkGraph<i8, i8> = NetworkGraph::scalar(0);
        store.retain_graph_tensors(&mut scalar_graph);
        assert_eq!(store.scalar_ref(ScalarRef::Alias(0)), &17);
    }

    #[test]
    fn overlay_retention_keeps_base_and_unmerged_addition_indices() {
        let base = NetworkStore {
            tensors: vec![10, 20, 30],
            scalar: vec![7],
            scalar_aliases: vec![Some(11)],
        };
        let mut overlay = NetworkStoreOverlay::new(&base);
        let first = overlay.push_tensor(40);
        let second = overlay.push_tensor(50);
        let mut graph: NetworkGraph<i8, i8> = NetworkGraph::scalar(0);
        let root = graph.graph.node_id(graph.head());
        graph.graph[root] = NetworkNode::Leaf(NetworkLeaf::TensorSum(vec![1, second]));
        overlay.retain_graph_tensors(&mut graph);
        assert_eq!(overlay.tensor(1), &20);
        assert_eq!(overlay.tensor(first), &40);
        assert_eq!(overlay.tensor(second), &50);
        assert_eq!(overlay.scalar_ref(ScalarRef::Alias(0)), &11);
        let (tensors, _, _) = overlay.into_additions();
        assert_eq!(tensors, [40, 50]);
        assert_eq!(base.tensor(1), &20);
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn tensor_retention_preserves_unreferenced_alias_definitions() {
        use symbolica::{atom::Atom, parse};

        use crate::network::{Network, tags::scalar_store_alias};

        let mut network: Network<NetworkStore<Mutex<i32>, Atom>, i8, i8> =
            Network::from_scalar(parse!("x+y"));
        let nested = network
            .store
            .add_scalar(scalar_store_alias(0) + parse!("z"));
        let aliases = network.alias_scalar_refs(|_, _| true);
        network.store.add_tensor(Mutex::new(1));
        network.store.retain_graph_tensors(&mut network.graph);
        assert_eq!(
            network.resolve_scalar_aliases(&aliases, scalar_store_alias(nested)),
            parse!("x+y+z")
        );
    }

    #[test]
    fn completed_execution_waves_reclaim_tensor_inputs_in_every_strategy() {
        use crate::{
            network::{
                ExecutionResult, Network, Sequential, SequentialExtract, SequentialRef,
                SmallestDegree,
                library::{DummyKey, DummyLibrary, DummyLibraryTensor, panicing::ErroringLibrary},
            },
            structure::{
                OrderedStructure,
                representation::{Euclidean, RepName},
            },
            tensors::data::DenseTensor,
        };

        #[cfg(feature = "symbolica")]
        let _parallel = crate::symbolic_parallelism::scoped_symbolica_rayon_setting_for_test(
            crate::symbolic_parallelism::SymbolicParallelism::Parallel,
            || true,
        );
        type Tensor = DenseTensor<f64, OrderedStructure<Euclidean>>;
        type Net = Network<NetworkStore<Tensor, f64>, DummyKey, DummyKey>;
        type LibTensor = DummyLibraryTensor<Tensor>;
        type Lib = DummyLibrary<Tensor, DummyKey>;
        type FnLib = ErroringLibrary<DummyKey>;
        let lib = Lib::new();
        let fn_lib = FnLib::new();
        let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(2, 1)]).into_canonical();
        let tensor =
            |data| Net::from_tensor(Tensor::from_storage_data(data, structure.clone()).unwrap());
        // The two inner sums can run in separate overlays before later waves
        // negate and combine them. Every stage must use the remapped indices.
        let original = -(tensor(vec![1.0, 2.0]) + tensor(vec![3.0, 4.0]))
            + -(tensor(vec![5.0, 6.0]) + tensor(vec![7.0, 8.0]));
        for strategy in 0..4 {
            let mut network = original.clone();
            match strategy {
                0 => network
                    .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib),
                1 => network
                    .execute::<SequentialRef, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib),
                2 => network.execute::<SequentialExtract, SmallestDegree, LibTensor, Lib, FnLib>(
                    &lib, &fn_lib,
                ),
                _ => {
                    network.execute_parallel::<SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                }
            }
            .unwrap();
            let ExecutionResult::Val(actual) =
                network.result_tensor::<LibTensor, Lib>(&lib).unwrap()
            else {
                panic!("expected a tensor result")
            };
            assert_eq!(actual.data, [-16.0, -20.0]);
        }

        // A self-loop-only network finishes before scheduling an operation wave.
        let structure = OrderedStructure::new(vec![
            Euclidean {}.new_slot(2, 1),
            Euclidean {}.new_slot(2, 1),
        ])
        .into_canonical();
        let mut trace = Net::from_tensor(
            Tensor::from_storage_data(vec![1.0, 2.0, 3.0, 4.0], structure).unwrap(),
        );
        trace
            .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
            .unwrap();
        let ExecutionResult::Val(value) = trace.result_scalar().unwrap() else {
            panic!("expected a trace")
        };
        assert_eq!(*value, 5.0);
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn numeric_prefix_split_shares_one_definition_between_signs() {
        use symbolica::{atom::AtomCore, parse};

        use super::split_numeric_prefix;

        for expression in ["x*y+3", "(x-y)*(a+b)-2*z", "-7*(x+1)^2*(y+2)", "(x+1)^3"] {
            let expression = parse!(expression);
            let (coefficient, core) = split_numeric_prefix(expression.as_view());
            let (negated_coefficient, negated_core) =
                split_numeric_prefix((-&expression).as_view());
            assert_eq!(core, negated_core, "{expression}");
            assert_eq!(negated_coefficient, -&coefficient);
            assert!((coefficient * core - &expression).expand().is_zero());
        }
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn component_aliasing_keeps_chain_contractions_exact() {
        use std::collections::HashMap;

        use symbolica::atom::{Atom, AtomCore};
        use symbolica::symbol;

        use crate::network::library::panicing::ErroringLibrary;
        use crate::network::library::{DummyKey, DummyLibrary, DummyLibraryTensor};
        use crate::network::{ExecutionResult, Network, Sequential, SmallestDegree};
        use crate::structure::OrderedStructure;
        use crate::structure::concrete_index::FlatIndex;
        use crate::structure::representation::{Euclidean, RepName};
        use crate::tensors::data::{DataTensor, SparseTensor};
        use crate::tensors::parametric::ParamTensor;

        type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
        type Net = Network<NetworkStore<Tensor, Atom>, DummyKey, DummyKey>;
        type LibTensor = DummyLibraryTensor<Tensor>;
        type Lib = DummyLibrary<Tensor, DummyKey>;
        type FnLib = ErroringLibrary<DummyKey>;
        const MIN_TENSOR_BYTES: usize = 256;
        const MIN_COMPONENT_BYTES: usize = 64;

        let lib = Lib::new();
        let fn_lib = FnLib::new();
        let guard = symbol!("spenso_alias_test::guard");
        // A 3x3 matrix between slots `ids` whose entries are linear in `name`.
        let matrix = |name: &str, ids: [usize; 2], scale: Atom| {
            let variable = Atom::var(symbol!(format!("spenso_alias_test::{name}").as_str()));
            let structure =
                OrderedStructure::new(ids.iter().map(|id| Euclidean {}.new_slot(3, *id)).collect())
                    .into_canonical();
            let elements = (0..9)
                .map(|entry| {
                    let value = &scale * (&variable + Atom::num(entry as i64 + 1));
                    (FlatIndex::from(entry), value)
                })
                .collect::<HashMap<_, _>>();
            Net::from_tensor(ParamTensor::composite(DataTensor::Sparse(SparseTensor {
                elements,
                zero: Atom::Zero,
                structure,
            })))
        };
        let chain = |first_scale: Atom, last_scale: Atom| {
            matrix("a", [1, 2], first_scale)
                * matrix("b", [2, 3], Atom::num(1))
                * matrix("c", [3, 4], Atom::num(1))
                * matrix("d", [4, 5], last_scale)
        };
        let components = |net: &Net| -> Vec<Atom> {
            match net.result_tensor::<LibTensor, Lib>(&lib).unwrap() {
                ExecutionResult::Val(tensor) => tensor.into_owned().tensor.to_bare_dense().data,
                ExecutionResult::Zero => Vec::new(),
                ExecutionResult::One => panic!("a contracted chain is a tensor"),
            }
        };
        let execute = |network: &Net, min_tensor_bytes: usize| {
            let mut network = network.clone();
            let mut aliases = network.alias_scalar_refs(|_, _| false);
            network
                .execute_with_component_aliasing::<Sequential, SmallestDegree, LibTensor, Lib, FnLib, _>(
                    &lib,
                    &fn_lib,
                    &mut aliases,
                    min_tensor_bytes,
                    MIN_COMPONENT_BYTES,
                    |component: &Atom| !component.contains_symbol(guard),
                )
                .unwrap();
            (network, aliases)
        };

        let guarded = Atom::var(guard);
        for last_scale in [Atom::num(1), guarded] {
            let network = chain(Atom::num(1), last_scale);
            let mut plain = network.clone();
            plain
                .execute::<Sequential, SmallestDegree, LibTensor, Lib, FnLib>(&lib, &fn_lib)
                .unwrap();
            let expected = components(&plain);

            // Tensors below the size gate are stored exactly as they come.
            let (unaliased, aliases) = execute(&network, usize::MAX);
            assert_eq!(aliases.component_aliases(), 0);
            assert_eq!(components(&unaliased), expected);

            let (aliased, aliases) = execute(&network, MIN_TENSOR_BYTES);
            assert!(aliases.component_aliases() > 0);
            let actual = components(&aliased);
            assert_eq!(actual.len(), expected.len());
            for (actual, expected) in actual.iter().zip(&expected) {
                assert!(actual.as_view().get_byte_size() < expected.as_view().get_byte_size());
                let resolved = aliases.resolve_atom(&aliased.store, actual.clone());
                assert!((resolved - expected).expand().is_zero());
            }
            // Guarded components stay visible: no definition hides the guard.
            for index in aliases.aliased_indices() {
                assert!(!aliased.store.scalar[index].contains_symbol(guard));
            }
        }

        // A chain and its negation share every definition with opposite signs:
        // the negated final factor surfaces as the leading sign of each
        // aliased result component, so the difference cancels exactly.
        let cancelling = chain(Atom::num(1), Atom::num(1)) + chain(Atom::num(1), Atom::num(-1));
        let (cancelled, aliases) = execute(&cancelling, MIN_TENSOR_BYTES);
        assert!(aliases.component_aliases() > 0);
        let cancelled = components(&cancelled);
        assert!(cancelled.iter().all(|component| component.is_zero()));
    }

    #[cfg(feature = "symbolica")]
    #[test]
    fn large_rational_factors_of_small_components_are_not_aliased() {
        type Tensor = ParamTensor<OrderedStructure<Euclidean>>;
        const MIN_BYTES: usize = 64;
        let large = Atom::num(10).pow(400) / Atom::num(3).pow(400);
        assert!(matches!(large.as_view(), AtomView::Num(_)));
        let compound = parse!("1+2*x+3*x^2+4*x^3+5*x^4+6*x^5+7*x^6+8*x^7");
        let small = &large * parse!("x+1");
        let handle = &large * scalar_store_alias(7);
        for wrapper in [&small, &handle] {
            assert!(is_aliasable_compound(wrapper.as_view(), MIN_BYTES));
        }
        assert!(is_aliasable_compound(compound.as_view(), MIN_BYTES));
        let structure = OrderedStructure::new(vec![Euclidean {}.new_slot(3, 1)]).into_canonical();
        let components = vec![small.clone(), handle.clone(), &large * &compound];
        let tensor = Tensor::composite(DataTensor::Dense(
            DenseTensor::from_storage_data(components, structure).unwrap(),
        ));
        let mut store = AliasingStore::new(
            NetworkStore::<Tensor, Atom>::default(),
            ScalarAliases::default(),
            0,
            MIN_BYTES,
            |_: &Atom| true,
        );
        let index = store.push_tensor(tensor);
        let DataTensor::Dense(aliased) = &store.tensor(index).tensor else {
            panic!("a dense tensor stays dense")
        };
        // Only the large definition becomes an alias.
        assert_eq!(
            aliased.data,
            [small, handle, &large * scalar_store_alias(0)]
        );
        let (store, aliases) = store.into_parts();
        assert_eq!(aliases.component_aliases(), 1);
        assert_eq!(store.scalar, [compound]);
    }
}
