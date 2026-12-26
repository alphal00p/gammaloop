//! The networks of the multiplet formulation: per graph and decoration the tensor network of the declared index
//! spaces, its exact contraction, the class bases of invariant tensors, the projection with its residual, and
//! the files of the DOT-only mode. The formats are frozen in [`formats`].

pub mod build;
pub mod components;
pub mod contract;
pub mod dotonly;
pub mod flavour;
pub mod formats;
pub mod forms;
pub mod project;
pub mod verify;
