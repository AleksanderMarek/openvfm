//! Timings of the fast path against the scalar reference.
//!
//! `cargo run --release --example bench_fast [-- quick]`

use std::hint::black_box;
use std::time::Instant;

use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::{Dataset, Measurements};
use vfm_rust::fast::{
    Backend, Elasticity, FastError, FastVonMises, LinearHardeningParams, LmOptions, Problem,
    SensitivityFields, SensitivityOptions, StressHistory,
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

/// With the E of the recorded timings, not that of the dataset.
fn full_data() -> Result<Dataset, &'static str> {
    let mut dataset = *Dataset::find("full_data").ok_or("unknown dataset")?;
    dataset.elasticity.youngs_modulus = 205_000.0;
    Ok(dataset)
}

/// Preparation, replacing virtual fields, and evaluation by kind of weights.
fn bench_preparation(data: &Measurements) -> Result<(), Box<dyn std::error::Error>> {
    let dataset = full_data()?;
    let f = dataset.load_deformation(data)?;
    let (material, truth) = (dataset.elasticity, dataset.truth);
    let (area, force) = (&data.coords.area, &data.force);
    let constant = [data.uniform_gradient()];
    // The same field, with one gradient per time step.
    let mut varying = constant.clone();
    let step = varying[0].gradient.time_steps[0].clone();
    varying[0].gradient.time_steps = vec![step; f.ntime()];
    let three = [varying[0].clone(), varying[0].clone(), varying[0].clone()];

    for threads in [1, 4, 8] {
        pool(threads).install(|| -> Result<(), FastError> {
            let name = |what: &str| format!("{what}, {threads} threads");
            bench(&name("prepare small strain"), 100, || {
                Problem::small_strain(material, &data.strain, &constant, area, force)
            });
            bench(&name("prepare large deformation"), 100, || {
                Problem::large_deformation(material, &f, &constant, area, force)
            });
            let mut small = Problem::small_strain(material, &data.strain, &constant, area, force)?;
            let mut large = Problem::large_deformation(material, &f, &constant, area, force)?;
            bench(&name("replace 1 constant field, large"), 200, || {
                large.set_virtual_fields(&constant)
            });
            bench(&name("replace 1 varying field, large"), 200, || {
                large.set_virtual_fields(&varying)
            });
            bench(&name("evaluate small, constant weights"), 200, || {
                small.evaluate(truth)
            });
            small.set_virtual_fields(&varying)?;
            bench(&name("evaluate small, varying weights"), 200, || {
                small.evaluate(truth)
            });
            bench(&name("evaluate large (varying weights, J)"), 200, || {
                large.evaluate(truth)
            });
            bench(&name("replace 3 varying fields, large"), 200, || {
                large.set_virtual_fields(&three)
            });
            bench(&name("evaluate large, 3 fields"), 200, || {
                large.evaluate(truth)
            });
            println!();
            Ok(())
        })?;
    }
    Ok(())
}

/// Building the virtual mesh, and one update of sensitivity-based virtual fields.
fn bench_sensitivity(data: &Measurements) -> Result<(), Box<dyn std::error::Error>> {
    let dataset = full_data()?;
    let uniform = [data.uniform_gradient()];
    let (area, force) = (&data.coords.area, &data.force);
    let material = dataset.elasticity;
    let f = dataset.load_deformation(data)?;
    let mut small = Problem::small_strain(material, &data.strain, &uniform, area, force)?;
    let mut large = Problem::large_deformation(material, &f, &uniform, area, force)?;
    let options = SensitivityOptions::default();
    let cases = [1, 4, 8].map(|n| [(n, "small"), (n, "large")]).concat();
    for (threads, formulation) in cases {
        let problem = match formulation {
            "small" => &mut small,
            _ => &mut large,
        };
        pool(threads).install(|| -> Result<(), FastError> {
            let name = |what: &str| format!("{what}, {formulation}, {threads} threads");
            bench(&name("build virtual mesh"), 50, || {
                SensitivityFields::new(problem, &data.coords, options)
            });
            let mut fields = SensitivityFields::new(problem, &data.coords, options)?;
            bench(&name("update 2 SB fields"), 100, || {
                problem.update_sensitivity_fields(&mut fields, dataset.truth)
            });
            bench(&name("evaluate 2 SB fields"), 200, || {
                problem.evaluate(dataset.truth)
            });
            println!();
            Ok(())
        })?;
    }
    Ok(())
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

    bench_preparation(&data)?;
    bench_sensitivity(&data)?;

    if !quick {
        let scalar = VMPlasticity::with_linear_hardening(200_000.0, 0.3, 210.0, 1600.0);
        bench("scalar reference, full stress", 20, || {
            scalar.calc_stress_from_increments(&increments)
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
