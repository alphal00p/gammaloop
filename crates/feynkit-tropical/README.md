# feynkit-tropical

`feynkit-tropical` implements the tropical Feynman sampling algorithm for loop
integrals in momentum space ([arXiv:2504.09613](https://arxiv.org/abs/2504.09613)).
The caller keeps full control over the integrand: the crate only generates
sample points, Jacobians and, optionally, intermediate metadata. Sampling is
generic over the floating-point type, so the same sampler works with `f64` and
with user-supplied higher-precision types.

The crate is part of the [FeynKit](https://github.com/alphal00p/gammaloop)
toolkit and provides GammaLoop's tropical Monte Carlo sampling. It is also
re-exported by the `feynkit` facade as `feynkit::tropical` when the `tropical`
feature is enabled.

## Features

- `dot` (off by default): DOT string and file constructors for sampler graphs.
  Programmatic graph construction needs no extra features.

## Example

Graphs are lists of undirected edges. Each edge names the two vertices it
connects, whether it is massive, and its weight ν_e; vertices that carry
incoming external momenta are listed separately. A `SampleGenerator<D>` samples
in `D` spatial dimensions and is built from the graph and its loop signature
matrix. Every sample needs the optional mass and the shift vector of each edge:

```rust
use feynkit_tropical::{Edge, Graph, TropicalSamplingSettings, vector::Vector};
use rand::SeedableRng;

// A massless triangle with edge weights 2/3.
let weight = 2.0 / 3.0;
let edges = vec![
    Edge { vertices: (0, 1), is_massive: false, weight },
    Edge { vertices: (1, 2), is_massive: false, weight },
    Edge { vertices: (2, 0), is_massive: false, weight },
];
let graph = Graph { edges, externals: vec![0, 1, 2] };
let sampler = graph.build_sampler::<3>(vec![vec![1]; 3]).unwrap();

let p1 = Vector::from_array([3.0, 4.0, 5.0]);
let p2 = Vector::from_array([6.0, 7.0, 8.0]);
let edge_data = vec![
    (None, Vector::new_from_num(&0.0)),
    (None, p1),
    (None, &p1 + &p2),
];

let settings = TropicalSamplingSettings::default();
let mut rng = rand::rngs::StdRng::seed_from_u64(42);
let sample = sampler
    .generate_sample_from_rng(edge_data, &settings, &mut rng)
    .unwrap();
println!("loop momentum {:?}, jacobian {}", sample.loop_momenta[0], sample.jacobian);
```

To drive the sampler from an external integrator, pass an explicit point of
the unit hypercube with `sampler.get_dimension()` coordinates to
`SampleGenerator::generate_sample_from_x_space_point` instead. Every coordinate
must lie strictly between zero and one. A `SamplingError` reports coordinates on
the boundary and inputs of the wrong length.

## Arbitrary precision

Implement `feynkit_tropical::float::MomTropFloat` for a floating-point type to
sample with it. Wrap foreign types in a newtype before implementing the trait.

The map from the unit hypercube to the loop momenta, including the quantile of
the gamma distribution, is evaluated in the precision of that type. The edge
weights and the quantities that the sampler precomputes from them are binary64:
the degrees of divergence, the probabilities of the sectors and the overall
normalization of the Jacobian.

## Origin and license

This crate continues the MIT-licensed
[`momtrop`](https://github.com/alphal00p/momtrop) library by the alphaLoop
authors, imported from revision `2c80fae4dfb0f136ee07f750efd225d84feff072`.
The Python bindings and paper run cards of the original repository are not part
of this crate; results of the original publication can be reproduced with
[GammaLoop](https://github.com/alphal00p/gammaloop).

Licensed under the MIT license.
