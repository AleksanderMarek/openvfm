//! Timings of the fast path against the scalar reference.
//!
//! `cargo run --release --example bench_fast [-- quick]`

use std::hint::black_box;
use std::time::Instant;

use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::Dataset;
use vfm_rust::fast::{
    Backend, Elasticity, FastVonMises, LinearHardeningParams, LmOptions, PackedStrain, Problem,
    StressHistory,
};

/// Run `f` for `warmup + repeats` times and print min and median of the repeats.
fn bench<R>(name: &str, repeats: usize, mut f: impl FnMut() -> R) {
    let warmup = repeats.div_ceil(10);
    let mut ms: Vec<f64> = (0..warmup + repeats)
        .map(|_| {
            let start = Instant::now();
            black_box(f());
            start.elapsed().as_secs_f64() * 1e3
        })
        .skip(warmup)
        .collect();
    ms.sort_by(f64::total_cmp);
    let (min, median) = (ms[0], ms[ms.len() / 2]);
    println!("{name:<44} min {min:>9.3} ms   median {median:>9.3} ms   (n={repeats})");
}

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .expect("thread pool")
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let quick = std::env::args().any(|a| a == "quick");

    let start = Instant::now();
    let data = Dataset::find("full_data")
        .ok_or("unknown dataset")?
        .load()?;
    println!(
        "file loading: {:.1} ms (once)",
        start.elapsed().as_secs_f64() * 1e3
    );

    let increments = data.strain.compute_increments();
    let fields = [data.uniform_field()];

    let elasticity = Elasticity::new(200_000.0, 0.3);
    let start_params = LinearHardeningParams {
        y0: 210.0,
        h: 1600.0,
    };
    let model = FastVonMises::new(elasticity, start_params)?;
    let problem = Problem::new(
        elasticity,
        &increments,
        &fields,
        &data.coords.area,
        &data.force,
    )?;
    println!(
        "{} valid points of {}, {} steps, backend {:?}\n",
        problem.strain().len(),
        data.coords.area.len(),
        increments.ntime(),
        Backend::detect()
    );

    if !quick {
        let scalar = VMPlasticity::with_linear_hardening(200_000.0, 0.3, 210.0, 1600.0);
        bench("scalar reference, full stress", 20, || {
            scalar.calc_stress_from_increments(&increments)
        });
        bench("packing strain (once per data set)", 20, || {
            PackedStrain::from_increments(&increments)
        });
    }

    let n = if quick { 200 } else { 400 };
    let packed = problem.strain();
    let mut history = StressHistory::for_strain(packed);
    if !quick {
        for backend in [Backend::Portable, Backend::Avx2] {
            let model = model.with_backend(backend);
            pool(1).install(|| {
                bench(&format!("full stress, 1 thread, {backend:?}"), 100, || {
                    model.stress_into(packed, &mut history)
                });
                bench(
                    &format!("work + Jacobian, 1 thread, {backend:?}"),
                    100,
                    || model.internal_work_and_jacobian(packed, problem.fields()),
                );
            });
        }
    }
    for threads in [1, 2, 4, 8] {
        println!();
        pool(threads).install(|| {
            bench(&format!("full stress, {threads} threads"), n, || {
                model.stress_into(packed, &mut history)
            });
            bench(&format!("work only, {threads} threads"), n, || {
                model.internal_work(packed, problem.fields())
            });
            bench(&format!("work + Jacobian, {threads} threads"), n, || {
                model.internal_work_and_jacobian(packed, problem.fields())
            });
            for (y0, h) in [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)] {
                let start = LinearHardeningParams { y0, h };
                let name = format!("identification from ({y0}, {h}), {threads} threads");
                bench(&name, n / 4, || {
                    problem.identify(start, &LmOptions::default())
                });
            }
        });
    }

    println!();
    for (y0, h) in [(210.0, 1600.0), (120.0, 500.0), (350.0, 4000.0)] {
        let start = LinearHardeningParams { y0, h };
        println!("{:?}", problem.identify(start, &LmOptions::default())?);
    }
    Ok(())
}
