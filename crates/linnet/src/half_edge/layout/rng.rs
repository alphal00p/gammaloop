//! The random numbers of the layout solvers, equal on every target.
//!
//! [`rand::rngs::SmallRng`] picks its generator by pointer width, Xoshiro256++
//! on 64-bit targets and Xoshiro128++ on 32-bit ones such as `wasm32`, and
//! `usize` ranges draw as many bits as a `usize` holds. A seeded layout would
//! then differ between a native build and the browser or Typst kernels.
//! [`LayoutRng`] is Xoshiro256++ seeded exactly as `SmallRng` seeds it on
//! 64-bit targets, and [`random_index`] draws indices from `u64` ranges, so
//! native layouts keep the results of their seeds and every target agrees.
use rand::{Error, Rng, RngCore, SeedableRng};

/// Xoshiro256++ (Blackman and Vigna, "Scrambled linear pseudorandom number
/// generators", ACM TOMS 47, 2021), with the seeding of `rand`'s 64-bit
/// `SmallRng`: [`SeedableRng::seed_from_u64`] fills the seed through PCG32,
/// and an all-zero seed, a fixed point of the generator, falls back to the
/// SplitMix64 expansion of zero.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) struct LayoutRng {
    state: [u64; 4],
}

/// The SplitMix64 expansion of `seed` into a full Xoshiro256++ state.
fn split_mix(mut seed: u64) -> [u64; 4] {
    const PHI: u64 = 0x9e37_79b9_7f4a_7c15;
    [(); 4].map(|()| {
        seed = seed.wrapping_add(PHI);
        let mut z = seed;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    })
}

impl SeedableRng for LayoutRng {
    type Seed = [u8; 32];

    fn from_seed(seed: Self::Seed) -> Self {
        let mut state = [0; 4];
        let (words, _) = seed.as_chunks::<8>();
        for (word, bytes) in state.iter_mut().zip(words) {
            *word = u64::from_le_bytes(*bytes);
        }
        if state == [0; 4] {
            state = split_mix(0);
        }
        Self { state }
    }
}

impl RngCore for LayoutRng {
    fn next_u32(&mut self) -> u32 {
        // The lowest bits have linear dependencies; keep the upper ones.
        (self.next_u64() >> 32) as u32
    }

    fn next_u64(&mut self) -> u64 {
        let [s0, s1, s2, s3] = &mut self.state;
        let result = s0.wrapping_add(*s3).rotate_left(23).wrapping_add(*s0);
        let t = *s1 << 17;
        *s2 ^= *s0;
        *s3 ^= *s1;
        *s1 ^= *s2;
        *s0 ^= *s3;
        *s2 ^= t;
        *s3 = s3.rotate_left(45);
        result
    }

    fn fill_bytes(&mut self, dest: &mut [u8]) {
        let (chunks, rest) = dest.as_chunks_mut::<8>();
        for chunk in chunks {
            *chunk = self.next_u64().to_le_bytes();
        }
        if rest.len() > 4 {
            rest.copy_from_slice(&self.next_u64().to_le_bytes()[..rest.len()]);
        } else if !rest.is_empty() {
            rest.copy_from_slice(&self.next_u32().to_le_bytes()[..rest.len()]);
        }
    }

    fn try_fill_bytes(&mut self, dest: &mut [u8]) -> Result<(), Error> {
        self.fill_bytes(dest);
        Ok(())
    }
}

/// A uniform index below `len`, drawn from a `u64` range so that it takes the
/// same bits of `rng` on every target. On 64-bit targets it equals
/// `rng.gen_range(0..len)`.
///
/// # Panics
/// Panics if `len` is zero, like `gen_range` on an empty range.
pub(super) fn random_index(rng: &mut (impl Rng + ?Sized), len: usize) -> usize {
    let index = rng.gen_range(0..len as u64);
    usize::try_from(index).expect("an index below a usize length fits a usize")
}

#[cfg(test)]
mod tests {
    #[cfg(target_pointer_width = "64")]
    use rand::rngs::SmallRng;

    use super::*;

    /// The first outputs of seed 2, pinned so that every target, 32-bit ones
    /// included, has to draw them.
    #[test]
    fn seeded_streams_are_pinned() {
        let mut rng = LayoutRng::seed_from_u64(2);
        let draws: Vec<u64> = (0..3).map(|_| rng.next_u64()).collect();
        assert_eq!(draws, PINNED_SEED_2);
        let mut zero = LayoutRng::from_seed([0; 32]);
        assert_eq!(zero.state, split_mix(0));
        assert_ne!(zero.next_u64(), 0);
    }

    const PINNED_SEED_2: [u64; 3] = [
        13_880_194_455_750_600_416,
        4_144_754_005_717_878_672,
        16_160_360_233_817_274_380,
    ];

    /// On 64-bit targets the generator is `SmallRng`, so native layouts keep
    /// the results of their seeds.
    #[cfg(target_pointer_width = "64")]
    #[test]
    fn matches_small_rng_on_64_bit_targets() {
        for seed in [0, 1, 2, 7, u64::MAX] {
            let mut ours = LayoutRng::seed_from_u64(seed);
            let mut small = SmallRng::seed_from_u64(seed);
            for len in 1..200 {
                assert_eq!(ours.next_u64(), small.next_u64());
                assert_eq!(ours.next_u32(), small.next_u32());
                assert_eq!(ours.gen::<f64>(), small.gen::<f64>());
                assert_eq!(random_index(&mut ours, len), small.gen_range(0..len));
                let (mut a, mut b) = ([0; 13], [0; 13]);
                ours.fill_bytes(&mut a);
                small.fill_bytes(&mut b);
                assert_eq!(a, b);
            }
        }
    }
}
