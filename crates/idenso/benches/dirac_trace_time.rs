mod dirac_trace;

use criterion::{BatchSize, Criterion, criterion_group, criterion_main};
use dirac_trace::PIPELINES;

/// Criterion times each pipeline on a freshly admitted, borrowed tensor:
/// `iter_batched_ref` prepares inputs and drops inputs and outputs outside
/// the measured region.
fn dirac_trace_time(criterion: &mut Criterion) {
    let mut group = criterion.benchmark_group("dirac_trace_time");
    group.sample_size(10);
    for workload in dirac_trace::all_workloads() {
        for (pipeline, simplify) in PIPELINES {
            group.bench_function(format!("{}/{pipeline}", workload.name), |bench| {
                bench.iter_batched_ref(
                    || dirac_trace::admit(&workload.expression),
                    |tensor| simplify(tensor),
                    BatchSize::SmallInput,
                );
            });
        }
    }
    group.finish();
}

criterion_group!(benches, dirac_trace_time);
criterion_main!(benches);
