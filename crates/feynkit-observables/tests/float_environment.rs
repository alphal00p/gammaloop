//! Subnormal handling of the validating and accumulating threads. The MXCSR tests
//! reproduce a host whose loaded library enabled flush-to-zero and
//! denormals-are-zero, which drops subnormal squares from the raw moments.

use feynkit_observables::FloatEnvironment;

#[test]
fn test_threads_keep_gradual_underflow() {
    let environment = FloatEnvironment::current();
    assert!(environment.has_gradual_underflow(), "{environment}");
    assert_eq!(environment.to_string(), "gradual underflow");
}

#[cfg(target_arch = "x86_64")]
mod mxcsr {
    use feynkit_kinematics::FourMomentum;
    use feynkit_observables::{
        Event, EventMetadata, EventProcessingSettings, FloatEnvironment, MomentCheck,
        MomentLocation, ObservableBundleDefinition, ObservableError,
    };
    use serde_json::json;
    use spenso::algebra::complex::Complex;

    const FLUSH_TO_ZERO: u32 = 0x8000;
    const DENORMALS_ARE_ZERO: u32 = 0x0040;

    /// Run `body` on a new thread whose MXCSR additionally has `bits` set.
    fn with_mxcsr<Value: Send>(bits: u32, body: impl FnOnce() -> Value + Send) -> Value {
        std::thread::scope(|scope| {
            scope
                .spawn(|| {
                    let mut csr = 0u32;
                    // SAFETY: STMXCSR stores the 32-bit control/status register to a
                    // valid, aligned local.
                    unsafe {
                        std::arch::asm!("stmxcsr [{}]", in(reg) &mut csr,
                            options(nostack, preserves_flags));
                    }
                    let forced = csr | bits;
                    // SAFETY: only the FTZ and DAZ control bits change, on a thread that
                    // exits after `body`; other threads keep their own register.
                    unsafe {
                        std::arch::asm!("ldmxcsr [{}]", in(reg) &forced,
                            options(nostack, readonly, preserves_flags));
                    }
                    body()
                })
                .join()
                .unwrap()
        })
    }

    #[test]
    fn probes_distinguish_every_subnormal_mode() {
        for (bits, flushes, reads_zero, name) in [
            (0, false, false, "gradual underflow"),
            (FLUSH_TO_ZERO, true, false, "flush-to-zero"),
            (DENORMALS_ARE_ZERO, false, true, "denormals-are-zero"),
            (
                FLUSH_TO_ZERO | DENORMALS_ARE_ZERO,
                true,
                true,
                "flush-to-zero and denormals-are-zero",
            ),
        ] {
            let environment = with_mxcsr(bits, FloatEnvironment::current);
            assert_eq!(
                (
                    environment.flushes_subnormal_results,
                    environment.reads_subnormals_as_zero
                ),
                (flushes, reads_zero),
                "{bits:#x}"
            );
            assert_eq!(environment.to_string(), name);
        }
    }

    #[test]
    fn moments_accumulated_under_flush_to_zero_are_located() {
        let settings: EventProcessingSettings = serde_json::from_value(json!({
            "quantities": {"x": {"type": "particle", "pdgs": [1], "quantity": "Px"}},
            "observables": {"h": {"quantity": "x", "x_min": 0.0, "x_max": 1.0, "n_bins": 4}},
        }))
        .unwrap();
        let definition = ObservableBundleDefinition::new(&settings).unwrap();
        let accumulate = || {
            let mut worker = definition.worker();
            // Three tiny weights in bin 1, whose squares are subnormal, and two empty draws.
            for weight in [2.6e-158, 0.0, 1.2e-155, 0.0, 3.1e-156] {
                let groups = if weight == 0.0 {
                    vec![]
                } else {
                    vec![vec![
                        Event::new(
                            vec![],
                            vec![FourMomentum::from_args(4.0, 0.3, 0.0, 0.0)],
                            vec![],
                            vec![1],
                            Complex::new(weight, 0.0),
                            EventMetadata::default(),
                        )
                        .unwrap(),
                    ]]
                };
                worker.accumulate_sample(&groups, &1.0).unwrap();
            }
            worker.take_delta()
        };
        accumulate().validate(&definition).unwrap();

        let flushed = with_mxcsr(FLUSH_TO_ZERO | DENORMALS_ARE_ZERO, accumulate);
        // A denormals-are-zero thread reads the expected subnormal square as zero too.
        with_mxcsr(FLUSH_TO_ZERO | DENORMALS_ARE_ZERO, || {
            flushed.validate(&definition)
        })
        .unwrap();
        let error = flushed.validate(&definition).unwrap_err();
        let ObservableError::InconsistentMoments(mismatch) = &error else {
            panic!("{error}");
        };
        assert_eq!(mismatch.histogram.as_deref(), Some("h"));
        assert_eq!(mismatch.location, MomentLocation::Bin(1));
        assert_eq!((mismatch.entries, mismatch.samples), (Some(3.0), 5));
        assert_eq!(mismatch.check, MomentCheck::Square);
        // Every square was below f64::MIN_POSITIVE and was flushed.
        assert_eq!(mismatch.actual, 0.0);
        assert!(mismatch.expected > 0.0 && mismatch.expected.is_subnormal());
        assert!(mismatch.float_environment.has_gradual_underflow());
        assert!(
            error
                .to_string()
                .contains("histogram 'h' bin 1 (3 entries in 5 samples"),
            "{error}"
        );
    }
}
