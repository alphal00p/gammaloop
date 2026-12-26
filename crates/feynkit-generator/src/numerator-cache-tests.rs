// Included inside generation.rs's existing #[cfg(test)] mod tests.
mod numerator_cache {
    use super::*;

    fn yang_mills_options(threads: usize) -> GenerationOptions {
        GenerationOptions::default()
            .with_loop_count(2, 2)
            .unwrap()
            .threads(threads)
    }

    fn dots(result: &GenerationResult) -> Vec<String> {
        result
            .diagrams
            .iter()
            .map(|diagram| diagram.to_dot().unwrap())
            .collect()
    }

    #[test]
    fn sharded_cache_enforces_capacity_and_keeps_recent_generation() {
        let cache = ShardedCache::new(4);
        for k in 0..20usize {
            cache.insert(k, k * 10);
            assert!(
                cache.len() <= 4,
                "after inserting {k}, len {} exceeded capacity 4",
                cache.len()
            );
            assert_eq!(cache.get(&k), Some(k * 10));
        }
        let zero = ShardedCache::new(0);
        zero.insert(1usize, "one");
        assert_eq!(zero.len(), 0, "capacity zero memoizes nothing");
        assert_eq!(zero.get(&1), None);
    }

    #[test]
    fn numerator_cache_maps_never_exceed_their_capacity() {
        let process = Process::new(["g"], ["g"]);
        let mut sizes = Vec::new();
        for capacity in [0, 3, GenerationOptions::DEFAULT_NUMERATOR_CACHE_CAPACITY] {
            let mut generator = Generator::new(Model::yang_mills());
            generator.numerators = Arc::new(NumeratorCache::new(capacity));
            let options = yang_mills_options(1).numerator_cache_capacity(capacity);
            let generated = generator
                .generate(&process, &options, GenerationType::Amplitude)
                .unwrap();
            assert!(generated.report.completed && !generated.diagrams.is_empty());
            let interactions = generator.numerators.interactions.len();
            let propagators = generator.numerators.propagators.len();
            assert!(
                interactions <= capacity && propagators <= capacity,
                "capacity {capacity}: {interactions} vertex and {propagators} edge numerators"
            );
            sizes.push((interactions, propagators));
        }
        assert_eq!(sizes[0], (0, 0), "capacity zero memoizes nothing");
        assert!(sizes[1].0 > 0 && sizes[1].1 > 0, "{sizes:?}");
        assert!(
            sizes[2].0 > 3 && sizes[2].1 > 3,
            "the capacity of three evicted entries: {sizes:?}"
        );
    }

    #[test]
    fn collected_diagrams_do_not_depend_on_the_numerator_cache_capacity() {
        let model = Arc::new(Model::yang_mills());
        let process = Process::new(["g"], ["g"]);
        let reference = process
            .generate_diagrams(Arc::clone(&model), &yang_mills_options(1))
            .unwrap();
        assert!(reference.report.completed);
        assert!(reference.diagrams.len() > 2, "{}", reference.diagrams.len());
        let expected = dots(&reference);
        for threads in [1, 4] {
            for capacity in [0, 1, 3] {
                let options = yang_mills_options(threads).numerator_cache_capacity(capacity);
                let generated = process
                    .generate_diagrams(Arc::clone(&model), &options)
                    .unwrap();
                assert!(generated.report.completed);
                assert_eq!(
                    dots(&generated),
                    expected,
                    "{threads} threads, capacity {capacity}"
                );
            }
        }
    }
}
