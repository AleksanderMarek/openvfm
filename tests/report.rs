//! The map viewer: its values against the solver's, and what ends up in the page.

mod common;

use std::collections::HashMap;

use common::{Specimen, TempFolder};
use vfm_rust::constitutive::vm_plasticity::VMPlasticity;
use vfm_rust::datasets::{Dataset, Formulation};
use vfm_rust::fast::{
    FastVonMises, LinearHardeningParams, LmOptions, Problem, SensitivityKind, StressHistory,
};
use vfm_rust::report::{self, Map, Report, START, ViewOptions};

const TEMPLATE: &str = include_str!("../examples/view/template.html");

/// The specimen as a dataset: small strain with a stress to compare with, like
/// `exact_linear`, or large deformation, like `full_data`.
fn dataset(folder: &TempFolder, large: bool) -> &'static Dataset {
    let like = Dataset::find(if large { "full_data" } else { "exact_linear" }).unwrap();
    // The viewer uses a virtual mesh of 10 x 10 elements.
    Specimen::new(2, 10).as_dataset(folder, like, large)
}

fn build(dataset: &'static Dataset, fields: Option<SensitivityKind>) -> Report {
    let options = ViewOptions {
        fields,
        ..Default::default()
    };
    report::build(dataset, options).unwrap()
}

fn map<'a>(report: &'a Report, id: &str) -> &'a Map {
    report.maps.iter().find(|m| m.id == id).unwrap()
}

/// Internal work of every field from the maps of the page, as
/// `sum(area J stress : virtual strain)`, against the solver's.
fn assert_work_follows_from_maps(report: &Report) {
    let dataset = report.dataset;
    let data = dataset.load().unwrap();
    let area: Vec<f64> = data.coords.area.iter().copied().collect();
    let large = report.formulation == Formulation::LargeDeformation;
    let compliance =
        (1.0 - 2.0 * dataset.elasticity.poisson_ratio) / dataset.elasticity.youngs_modulus;
    let s = ["11", "22", "12"].map(|c| &map(report, &format!("stress_{c}")).values);
    for (k, work) in report.work.iter().enumerate() {
        let w = ["11", "22", "12"].map(|c| &map(report, &format!("virtual_{k}_{c}")).values);
        let largest = work.internal.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
        for t in 0..report.force.len() {
            // A field which is constant in time has one step.
            let w = w.map(|w| &w[t.min(w.len() - 1)]);
            let sum: f64 = report
                .points
                .iter()
                .enumerate()
                .map(|(i, &g)| {
                    let (s11, s22, s12) = (s[0][t][i], s[1][t][i], s[2][t][i]);
                    let j = if large {
                        (compliance * (s11 + s22)).exp()
                    } else {
                        1.0
                    };
                    area[g] * j * (s11 * w[0][i] + s22 * w[1][i] + 2.0 * s12 * w[2][i])
                })
                .sum();
            assert!(
                (sum - work.internal[t]).abs() <= 2e-6 * largest,
                "{} step {t}: {sum} != {}",
                work.label,
                work.internal[t]
            );
            let difference = work.internal[t] - work.external[t];
            assert!((difference - work.residual[t]).abs() <= 1e-9 * largest);
        }
    }
}

#[test]
fn maps_are_the_solver_values() {
    let folder = TempFolder::new("maps");
    let small = dataset(&folder, false);
    let report = build(small, None);
    let dataset = report.dataset;
    let data = dataset.load().unwrap();
    let nx = report.shape.1;

    let problem = Problem::small_strain(
        dataset.elasticity,
        &data.strain,
        &[data.uniform_gradient()],
        &data.coords.area,
        &data.force,
    )
    .unwrap();
    let fit = problem.identify(START, &LmOptions::default()).unwrap();
    assert_eq!(report.fit.params, fit.params);
    assert_eq!(report.points.len(), problem.strain().len());

    let stress = |y0: f64, h: f64| {
        let mut history = StressHistory::for_strain(problem.strain());
        FastVonMises::new(dataset.elasticity, LinearHardeningParams { y0, h })
            .unwrap()
            .stress_into(problem.strain(), &mut history)
            .unwrap();
        history.to_time_series(problem.strain())
    };
    let LinearHardeningParams { y0, h } = fit.params;
    let (ours, soft) = (stress(y0, h), stress(y0, 0.85 * h));
    let fe = dataset.load_fe_stress().unwrap().unwrap();
    for t in [0, 4, 9] {
        for (i, &g) in report.points.iter().enumerate() {
            let at = (g / nx, g % nx);
            let strain = data.strain.time_steps[t].at_point(at.0, at.1);
            assert_eq!(map(&report, "strain_22").values[t][i], strain.1);
            let s = ours.time_steps[t].at_point(at.0, at.1);
            assert_eq!(map(&report, "stress_22").values[t][i], s.1);
            assert_eq!(
                map(&report, "von_mises").values[t][i],
                report::von_mises(s.0, s.1, s.2)
            );
            assert_eq!(
                map(&report, "sensitivity_H_22").values[t][i],
                s.1 - soft.time_steps[t].at_point(at.0, at.1).1
            );
            assert_eq!(
                map(&report, "fe_difference_22").values[t][i],
                s.1 - fe.time_steps[t].at_point(at.0, at.1).1
            );
        }
    }

    // Equivalent plastic strain against the scalar reference.
    let model = VMPlasticity::with_linear_hardening(
        dataset.elasticity.youngs_modulus,
        dataset.elasticity.poisson_ratio,
        y0,
        h,
    );
    let (_, peeq) = model.calc_stress_from_increments(&data.strain.compute_increments());
    let last = map(&report, "peeq").values.last().unwrap();
    let error = report
        .points
        .iter()
        .zip(last)
        .map(|(&g, p)| (p - peeq[[g / nx, g % nx]]).abs())
        .fold(0.0, f64::max);
    println!("max equivalent plastic strain error {error:e}");
    assert!(error < 1e-6);

    // The uniform field is constant: 1 / height along 22.
    let uniform = &map(&report, "virtual_0_22").values;
    assert_eq!(uniform.len(), 1);
    let expected = 1.0 / data.coords.calc_roi_height();
    assert!(uniform[0].iter().all(|&v| v == expected));
    assert!(
        map(&report, "virtual_0_11").values[0]
            .iter()
            .all(|&v| v == 0.0)
    );
    assert_eq!(report.work[0].external, report.force);
    assert_work_follows_from_maps(&report);
}

#[test]
fn work_follows_from_the_maps_in_large_deformation() {
    let folder = TempFolder::new("large");
    let report = build(dataset(&folder, true), None);
    assert_eq!(report.formulation, Formulation::LargeDeformation);
    assert!(report.maps.iter().all(|m| !m.id.starts_with("fe_")));
    assert_work_follows_from_maps(&report);
}

#[test]
fn work_follows_from_the_maps_with_sensitivity_fields() {
    for (large, formulation) in [
        (false, Formulation::SmallStrain),
        (true, Formulation::LargeDeformation),
    ] {
        let folder = TempFolder::new(&format!("sensitivity_{large}"));
        let report = build(dataset(&folder, large), Some(SensitivityKind::Total));
        assert_eq!(report.formulation, formulation);
        assert_eq!(report.work.len(), 2);
        assert_work_follows_from_maps(&report);
    }
}

// ---- the page ---------------------------------------------------------------

/// A map as the page holds it.
struct Stored {
    lo: Vec<f64>,
    hi: Vec<f64>,
    data: Vec<u8>,
}

/// The text after `key` up to the next `end`.
fn between<'a>(text: &'a str, key: &str, end: char) -> &'a str {
    let rest = &text[text.find(key).unwrap() + key.len()..];
    &rest[..rest.find(end).unwrap()]
}

fn numbers(text: &str) -> Vec<f64> {
    text.split(',').map(|v| v.parse().unwrap()).collect()
}

fn base64_decode(text: &str) -> Vec<u8> {
    let (mut bits, mut n, mut out) = (0_u32, 0, Vec::new());
    for c in text.bytes().take_while(|&c| c != b'=') {
        let v = match c {
            b'A'..=b'Z' => c - b'A',
            b'a'..=b'z' => c - b'a' + 26,
            b'0'..=b'9' => c - b'0' + 52,
            b'+' => 62,
            _ => {
                assert_eq!(c, b'/');
                63
            }
        };
        bits = (bits << 6) | u32::from(v);
        n += 6;
        if n >= 8 {
            n -= 8;
            out.push((bits >> n) as u8);
        }
    }
    out
}

#[test]
fn values_decoded_from_the_page_match_to_half_a_code() {
    let folder = TempFolder::new("page");
    let small = dataset(&folder, false);
    let report = build(small, Some(SensitivityKind::Incremental));
    let html = report.to_html(TEMPLATE).unwrap();

    // Nothing is fetched: the only address is the name of the SVG namespace.
    let addresses = html.matches("http://").count() + html.matches("https://").count();
    assert_eq!(
        addresses,
        html.matches("http://www.w3.org/2000/svg").count()
    );
    for tag in ["<link", "<img", "<iframe", "src=", "@import", "url("] {
        assert!(!TEMPLATE.contains(tag), "{tag}");
    }

    let json = report.to_json().unwrap();
    // Base64 has neither brackets, commas, colons nor minus signs.
    for word in [":NaN", ",NaN", "[NaN", ":inf", ",inf", "[inf", "-inf"] {
        assert!(!json.contains(word), "{word}");
    }
    let points = base64_decode(between(&json, "\"points\":\"", '"'));
    let points: Vec<usize> = points
        .chunks(4)
        .map(|b| u32::from_le_bytes(b.try_into().unwrap()) as usize)
        .collect();
    assert_eq!(points, report.points);

    let mut stored = HashMap::new();
    for text in json.split("{\"id\":").skip(1) {
        stored.insert(
            between(text, "\"", '"'),
            Stored {
                lo: numbers(between(text, "\"lo\":[", ']')),
                hi: numbers(between(text, "\"hi\":[", ']')),
                data: base64_decode(between(text, "\"data\":\"", '"')),
            },
        );
    }
    assert_eq!(stored.len(), report.maps.len());
    for map in &report.maps {
        let page = &stored[map.id.as_str()];
        assert_eq!(page.lo.len(), map.values.len());
        assert_eq!(page.data.len(), 2 * map.values.len() * points.len());
        for (t, (values, codes)) in map
            .values
            .iter()
            .zip(page.data.chunks(2 * points.len()))
            .enumerate()
        {
            let (lo, hi) = (page.lo[t], page.hi[t]);
            for (v, code) in values.iter().zip(codes.chunks(2)) {
                let code = u16::from_le_bytes([code[0], code[1]]);
                let decoded = lo + f64::from(code) * ((hi - lo) / 65535.0);
                assert!(
                    (decoded - v).abs() <= (hi - lo) / 131070.0 * 1.000_001,
                    "{} step {t}: {decoded} != {v}",
                    map.id
                );
            }
        }
    }
}

#[test]
fn rejects_dx_outside_zero_to_one() {
    for perturbation in [0.0, 1.0, f64::NAN] {
        let options = ViewOptions {
            perturbation,
            ..Default::default()
        };
        assert!(report::build(Dataset::find("exact_linear").unwrap(), options).is_err());
    }
}
