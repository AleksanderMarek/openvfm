//! Full-field results of one identification, for the map viewer
//! (`examples/view.rs`): what is shown, and how it is stored in the page.
//!
//! Only the valid points are kept. Each map is stored as 16-bit codes with its own
//! minimum and maximum at every load step, so a decoded value differs from the
//! solver's by at most `(max - min) / 131070` of that step.

use std::error::Error;
use std::fmt::Write;
use std::time::Instant;

use crate::datasets::{Dataset, Formulation};
use crate::fast::{
    FastError, FastVonMises, Fit, LinearHardeningParams, LmOptions, Problem, SensitivityFields,
    SensitivityKind, SensitivityOptions, StressHistory, UpdateRule,
};
use crate::kinematics;
use crate::models::{GradientSeries, TimeSeries, VirtualGradient};

/// Start of the identification, away from the true parameters.
pub const START: LinearHardeningParams = LinearHardeningParams {
    y0: 120.0,
    h: 500.0,
};

/// Identification runs behind the reported time.
const RUNS: usize = 5;

#[derive(Clone, Copy, Debug)]
pub struct ViewOptions {
    /// `None` for the default of the dataset (small strain for sensitivity-based
    /// virtual fields, which need it).
    pub formulation: Option<Formulation>,
    /// `None` for the uniform virtual field.
    pub fields: Option<SensitivityKind>,
    /// Relative perturbation dX, for the sensitivity maps and fields.
    pub perturbation: f64,
}

impl Default for ViewOptions {
    fn default() -> Self {
        Self {
            formulation: None,
            fields: None,
            perturbation: SensitivityOptions::default().perturbation,
        }
    }
}

/// A quantity at every valid point, `values[step][point]`. A map which does not
/// change with the load step has one step.
pub struct Map {
    pub id: String,
    pub group: String,
    pub label: String,
    pub unit: &'static str,
    /// Signed quantities get a diverging colour scale centred on zero.
    pub signed: bool,
    pub values: Vec<Vec<f64>>,
}

/// Internal and external virtual work of one field at every load step.
pub struct Work {
    pub label: String,
    pub internal: Vec<f64>,
    pub external: Vec<f64>,
    pub residual: Vec<f64>,
}

pub struct Report {
    pub dataset: &'static Dataset,
    pub formulation: Formulation,
    pub fields: Option<SensitivityKind>,
    pub perturbation: f64,
    pub fit: Fit,
    /// Fastest of [`RUNS`] identifications.
    pub fit_ms: f64,
    pub shape: (usize, usize),
    /// Row-major grid index of each valid point, in increasing order.
    pub points: Vec<usize>,
    /// Coordinate of the first column, and the step between columns, in mm.
    pub x_axis: (f64, f64),
    /// The same for rows; the step is negative where row 0 is at the top.
    pub y_axis: (f64, f64),
    pub force: Vec<f64>,
    pub maps: Vec<Map>,
    pub work: Vec<Work>,
}

/// Identify `dataset` and collect what the viewer shows. Stress, sensitivity and
/// virtual work are at the identified parameters.
pub fn build(dataset: &'static Dataset, options: ViewOptions) -> Result<Report, Box<dyn Error>> {
    let ViewOptions {
        fields: kind,
        perturbation: dx,
        ..
    } = options;
    if !(dx > 0.0 && dx < 1.0) {
        return Err(FastError::InvalidOption("dx must be between 0 and 1").into());
    }
    let formulation = options.formulation.unwrap_or_else(|| match kind {
        Some(_) => Formulation::SmallStrain,
        None => dataset.default_formulation(),
    });
    let data = dataset.load()?;
    let deformation = match formulation {
        Formulation::SmallStrain => None,
        Formulation::LargeDeformation => Some(dataset.load_deformation(&data)?),
    };
    let uniform = [data.uniform_gradient()];
    let (area, force) = (&data.coords.area, &data.force);
    let mut problem = match &deformation {
        Some(f) => Problem::large_deformation(dataset.elasticity, f, &uniform, area, force)?,
        None => Problem::small_strain(dataset.elasticity, &data.strain, &uniform, area, force)?,
    };
    let mut sensitivity = match kind {
        Some(kind) => {
            let settings = SensitivityOptions {
                kind,
                perturbation: dx,
                ..Default::default()
            };
            Some(SensitivityFields::new(&problem, &data.coords, settings)?)
        }
        None => None,
    };

    let mut fit_ms = f64::INFINITY;
    let mut fit = None;
    for _ in 0..RUNS {
        let lm = LmOptions::default();
        let start = Instant::now();
        let result = match &mut sensitivity {
            Some(fields) => {
                problem.identify_with_sensitivity(fields, START, &lm, UpdateRule::SELECTIVE)?
            }
            None => problem.identify(START, &lm)?,
        };
        fit_ms = fit_ms.min(start.elapsed().as_secs_f64() * 1e3);
        fit = Some(result);
    }
    let fit = fit.ok_or(FastError::Empty)?;

    let strain = match &deformation {
        Some(f) => kinematics::log_strain(f)?,
        None => data.strain,
    };
    let points = valid_points(&strain);
    let shape = strain.shape;
    let x_axis = axis(&points, |g| (g % shape.1, data.coords.x.iter().nth(g)))?;
    let y_axis = axis(&points, |g| (g / shape.1, data.coords.y.iter().nth(g)))?;

    let mut maps = Vec::new();
    for (c, name) in ["11", "22", "12"].into_iter().enumerate() {
        maps.push(Map {
            id: format!("strain_{name}"),
            group: "Strain".into(),
            label: format!("Strain {name}"),
            unit: "-",
            signed: true,
            values: component(&strain, c, &points),
        });
    }

    let stress_at = |y0: f64, h: f64| -> Result<TimeSeries, FastError> {
        let mut history = StressHistory::for_strain(problem.strain());
        FastVonMises::new(dataset.elasticity, LinearHardeningParams { y0, h })?
            .stress_into(problem.strain(), &mut history)?;
        Ok(history.to_time_series(problem.strain()))
    };
    let LinearHardeningParams { y0, h } = fit.params;
    let stress = stress_at(y0, h)?;
    let stress_values: [_; 3] = std::array::from_fn(|c| component(&stress, c, &points));
    let von_mises: Vec<Vec<f64>> = (0..stress.ntime())
        .map(|t| {
            let [a, b, c] = stress_values.each_ref().map(|s| &s[t]);
            (0..points.len())
                .map(|i| von_mises(a[i], b[i], c[i]))
                .collect()
        })
        .collect();
    for (name, values) in ["11", "22", "12"].into_iter().zip(&stress_values) {
        maps.push(Map {
            id: format!("stress_{name}"),
            group: "Stress".into(),
            label: format!("Stress {name}"),
            unit: "MPa",
            signed: true,
            values: values.clone(),
        });
    }
    maps.push(Map {
        id: "von_mises".into(),
        group: "Stress".into(),
        label: "Von Mises stress".into(),
        unit: "MPa",
        signed: false,
        values: von_mises.clone(),
    });
    // With linear hardening a yielding point has von Mises stress Y0 + H p, and p
    // never decreases. Without hardening p cannot be found from the stress.
    if h > 0.0 {
        let mut peeq = vec![0.0_f64; points.len()];
        let values = von_mises
            .iter()
            .map(|step| {
                for (p, q) in peeq.iter_mut().zip(step) {
                    *p = p.max((q - y0) / h);
                }
                peeq.clone()
            })
            .collect();
        maps.push(Map {
            id: "peeq".into(),
            group: "Plasticity".into(),
            label: "Equivalent plastic strain".into(),
            unit: "-",
            signed: false,
            values,
        });
    }

    if formulation == Formulation::SmallStrain
        && let Some(fe) = dataset.load_fe_stress()?
    {
        if fe.shape != shape || fe.ntime() != stress.ntime() {
            return Err(FastError::Shape("FE stress and strain differ").into());
        }
        for (c, name) in ["11", "22", "12"].into_iter().enumerate() {
            let mut values = component(&fe, c, &points);
            for (fe, ours) in values.iter_mut().zip(&stress_values[c]) {
                for (fe, ours) in fe.iter_mut().zip(ours) {
                    *fe = ours - *fe;
                }
            }
            maps.push(Map {
                id: format!("fe_difference_{name}"),
                group: "Reconstructed minus FE stress".into(),
                label: format!("Stress {name} minus FE"),
                unit: "MPa",
                signed: true,
                values,
            });
        }
    }

    // Virtual strain per field, as the solver weighs the stress with it.
    let (gradients, scales, names): (Vec<VirtualGradient>, Vec<f64>, Vec<&str>) = match &sensitivity
    {
        Some(fields) => (
            fields.to_gradients(&data.coords).into(),
            fields.scales().into(),
            vec!["field for Y0", "field for H"],
        ),
        None => (uniform.into(), vec![1.0], vec!["uniform field"]),
    };
    for (k, ((gradient, scale), name)) in gradients.iter().zip(&scales).zip(&names).enumerate() {
        let virtual_strain = virtual_strain(gradient, deformation.as_ref(), &points)?;
        for (c, (part, mut values)) in ["11", "22", "12"]
            .into_iter()
            .zip(virtual_strain)
            .enumerate()
        {
            values.iter_mut().flatten().for_each(|v| *v *= scale);
            maps.push(Map {
                id: format!("virtual_{k}_{}", ["11", "22", "12"][c]),
                group: format!("Virtual strain, {name}"),
                label: format!("Virtual strain {part}, {name}"),
                unit: if sensitivity.is_some() {
                    "1/mm, scaled"
                } else {
                    "1/mm"
                },
                signed: true,
                values,
            });
        }
    }

    // Total stress sensitivity; the page takes increments from it.
    for (parameter, varied) in [
        ("Y0", stress_at(y0 * (1.0 - dx), h)?),
        ("H", stress_at(y0, h * (1.0 - dx))?),
    ] {
        for (c, name) in ["11", "22", "12"].into_iter().enumerate() {
            let mut values = component(&varied, c, &points);
            for (varied, reference) in values.iter_mut().zip(&stress_values[c]) {
                for (varied, reference) in varied.iter_mut().zip(reference) {
                    *varied = reference - *varied;
                }
            }
            maps.push(Map {
                id: format!("sensitivity_{parameter}_{name}"),
                group: format!("Stress sensitivity to {parameter}"),
                label: format!("Sensitivity to {parameter}, stress {name}, total"),
                unit: "MPa",
                signed: true,
                values,
            });
        }
    }

    // Virtual work, from the solver.
    let internal = FastVonMises::new(dataset.elasticity, fit.params)?
        .with_volume_change(deformation.is_some())
        .internal_work(problem.strain(), problem.fields())?;
    let residuals = problem.evaluate(fit.params)?.residuals;
    let nfields = names.len();
    let work = names
        .iter()
        .enumerate()
        .map(|(k, name)| {
            let of = |v: &[f64]| v.iter().skip(k).step_by(nfields).copied().collect();
            let internal_k: Vec<f64> = of(&internal);
            let residual: Vec<f64> = of(&residuals);
            Work {
                label: (*name).into(),
                external: internal_k
                    .iter()
                    .zip(&residual)
                    .map(|(i, r)| i - r)
                    .collect(),
                internal: internal_k,
                residual,
            }
        })
        .collect();

    Ok(Report {
        dataset,
        formulation,
        fields: kind,
        perturbation: dx,
        fit,
        fit_ms,
        shape,
        points,
        x_axis,
        y_axis,
        force: data.force.values,
        maps,
        work,
    })
}

/// Von Mises stress in plane stress.
pub fn von_mises(s11: f64, s22: f64, s12: f64) -> f64 {
    (s11 * s11 - s11 * s22 + s22 * s22 + 3.0 * s12 * s12).sqrt()
}

/// Points with a strain at every load step, as the solver selects them.
fn valid_points(strain: &TimeSeries) -> Vec<usize> {
    let (ny, nx) = strain.shape;
    (0..ny * nx)
        .filter(|&g| {
            strain.time_steps.iter().all(|step| {
                let (a, b, c) = step.at_point(g / nx, g % nx);
                a.is_finite() && b.is_finite() && c.is_finite()
            })
        })
        .collect()
}

fn component(series: &TimeSeries, c: usize, points: &[usize]) -> Vec<Vec<f64>> {
    let nx = series.shape.1;
    series
        .time_steps
        .iter()
        .map(|step| {
            let grid = [&step.c11, &step.c22, &step.c12][c];
            points.iter().map(|&g| grid[[g / nx, g % nx]]).collect()
        })
        .collect()
}

/// `[W11, W22, W12]` at the valid points. Under small strain `W = sym(G)`; a
/// constant field then has one step.
fn virtual_strain(
    field: &VirtualGradient,
    deformation: Option<&GradientSeries>,
    points: &[usize],
) -> Result<[Vec<Vec<f64>>; 3], Box<dyn Error>> {
    if let Some(f) = deformation {
        let mapped = kinematics::material_virtual_field(f, field)?;
        return Ok(std::array::from_fn(|c| {
            component(&mapped.strain, c, points)
        }));
    }
    let nx = field.gradient.shape.1;
    Ok(std::array::from_fn(|c| {
        field
            .gradient
            .time_steps
            .iter()
            .map(|step| {
                points
                    .iter()
                    .map(|&g| {
                        let [g11, g12, g21, g22] = step.at_point(g / nx, g % nx);
                        [g11, g22, 0.5 * (g12 + g21)][c]
                    })
                    .collect()
            })
            .collect()
    }))
}

/// Start and step of one coordinate of a regular grid, by least squares over the
/// valid points. `get` gives the column (or row) and coordinate of a grid point.
fn axis<'a>(
    points: &[usize],
    get: impl Fn(usize) -> (usize, Option<&'a f64>),
) -> Result<(f64, f64), FastError> {
    let pairs = points
        .iter()
        .map(|&g| match get(g) {
            (i, Some(v)) if v.is_finite() => Ok((i as f64, *v)),
            _ => Err(FastError::NonFinite("coordinates")),
        })
        .collect::<Result<Vec<_>, _>>()?;
    let n = pairs.len() as f64;
    let mi = pairs.iter().map(|p| p.0).sum::<f64>() / n;
    let mv = pairs.iter().map(|p| p.1).sum::<f64>() / n;
    let sii: f64 = pairs.iter().map(|p| (p.0 - mi).powi(2)).sum();
    let siv: f64 = pairs.iter().map(|p| (p.0 - mi) * (p.1 - mv)).sum();
    if sii == 0.0 {
        return Err(FastError::Shape("the specimen is one point wide"));
    }
    let step = siv / sii;
    let first = mv - step * mi;
    // The page draws each grid point as a rectangle of this regular grid.
    if pairs
        .iter()
        .any(|&(i, v)| (first + step * i - v).abs() > 0.05 * step.abs())
    {
        return Err(FastError::Unsupported("the viewer needs a regular grid"));
    }
    Ok((first, step))
}

/// Minimum, maximum and 16-bit codes of one step.
fn quantise(values: &[f64]) -> Result<(f64, f64, Vec<u8>), FastError> {
    if values.iter().any(|v| !v.is_finite()) {
        return Err(FastError::NonFinite("a map of the viewer"));
    }
    let lo = values.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = values.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if values.is_empty() {
        return Err(FastError::Empty);
    }
    let per_unit = if hi > lo { 65535.0 / (hi - lo) } else { 0.0 };
    let bytes = values
        .iter()
        .flat_map(|v| (((v - lo) * per_unit).round() as u16).to_le_bytes())
        .collect();
    Ok((lo, hi, bytes))
}

fn base64(bytes: &[u8], out: &mut String) {
    const ALPHABET: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    out.reserve(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let mut b = [0; 3];
        b[..chunk.len()].copy_from_slice(chunk);
        let n = u32::from_be_bytes([0, b[0], b[1], b[2]]);
        for i in 0..4 {
            out.push(if i <= chunk.len() {
                ALPHABET[(n >> (18 - 6 * i)) as usize & 63] as char
            } else {
                '='
            });
        }
    }
}

/// A JSON string which is also safe inside a `<script>` element.
pub fn json_string(text: &str) -> String {
    let mut out = String::from("\"");
    for c in text.chars() {
        match c {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            c if c < ' ' || "<>&\u{2028}\u{2029}".contains(c) => {
                // Writing to a String cannot fail.
                let _ = write!(out, "\\u{:04x}", c as u32);
            }
            c => out.push(c),
        }
    }
    out.push('"');
    out
}

fn json_numbers(values: &[f64]) -> Result<String, FastError> {
    if values.iter().any(|v| !v.is_finite()) {
        return Err(FastError::NonFinite("a value of the viewer"));
    }
    let parts: Vec<String> = values.iter().map(|v| format!("{v:e}")).collect();
    Ok(format!("[{}]", parts.join(",")))
}

impl Report {
    /// The data of the page. Every number in it is finite.
    pub fn to_json(&self) -> Result<String, FastError> {
        let number = |v: f64| {
            if v.is_finite() {
                Ok(format!("{v:e}"))
            } else {
                Err(FastError::NonFinite("a value of the viewer"))
            }
        };
        let Dataset {
            name,
            description,
            elasticity,
            truth,
            ..
        } = *self.dataset;
        let formulation = match self.formulation {
            Formulation::SmallStrain => "small",
            Formulation::LargeDeformation => "large",
        };
        let fields = match self.fields {
            None => "uniform",
            Some(SensitivityKind::Total) => "total",
            Some(SensitivityKind::Incremental) => "incremental",
        };
        let mut out = String::new();
        let mut point_bytes = Vec::with_capacity(4 * self.points.len());
        for &g in &self.points {
            point_bytes.extend_from_slice(&(g as u32).to_le_bytes());
        }
        // Writing to a String cannot fail.
        let _ = write!(
            out,
            "{{\"dataset\":{},\"description\":{},\"formulation\":\"{formulation}\",\
             \"fields\":\"{fields}\",\"dx\":{},\"E\":{},\"nu\":{},\
             \"truth\":{},\"identified\":{},\"ssr\":{},\"evaluations\":{},\
             \"fieldUpdates\":{},\"converged\":{},\"fitMs\":{},\"runs\":{RUNS},\
             \"start\":{},\"shape\":[{},{}],\"xAxis\":{},\"yAxis\":{},\"force\":{},",
            json_string(name),
            json_string(description),
            number(self.perturbation)?,
            number(elasticity.youngs_modulus)?,
            number(elasticity.poisson_ratio)?,
            json_numbers(&[truth.y0, truth.h])?,
            json_numbers(&[self.fit.params.y0, self.fit.params.h])?,
            number(self.fit.ssr)?,
            self.fit.evaluations,
            self.fit.field_updates,
            self.fit.converged,
            number(self.fit_ms)?,
            json_numbers(&[START.y0, START.h])?,
            self.shape.0,
            self.shape.1,
            json_numbers(&[self.x_axis.0, self.x_axis.1])?,
            json_numbers(&[self.y_axis.0, self.y_axis.1])?,
            json_numbers(&self.force)?,
        );
        out.push_str("\"points\":\"");
        base64(&point_bytes, &mut out);
        out.push_str("\",\"work\":[");
        for (i, work) in self.work.iter().enumerate() {
            let _ = write!(
                out,
                "{}{{\"label\":{},\"internal\":{},\"external\":{},\"residual\":{}}}",
                if i == 0 { "" } else { "," },
                json_string(&work.label),
                json_numbers(&work.internal)?,
                json_numbers(&work.external)?,
                json_numbers(&work.residual)?,
            );
        }
        out.push_str("],\"maps\":[");
        for (i, map) in self.maps.iter().enumerate() {
            let (mut lo, mut hi, mut data) = (Vec::new(), Vec::new(), Vec::new());
            for step in &map.values {
                let (a, b, bytes) = quantise(step)?;
                lo.push(a);
                hi.push(b);
                data.extend(bytes);
            }
            let _ = write!(
                out,
                "{}{{\"id\":{},\"group\":{},\"label\":{},\"unit\":{},\"signed\":{},\
                 \"lo\":{},\"hi\":{},\"data\":\"",
                if i == 0 { "" } else { "," },
                json_string(&map.id),
                json_string(&map.group),
                json_string(&map.label),
                json_string(map.unit),
                map.signed,
                json_numbers(&lo)?,
                json_numbers(&hi)?,
            );
            base64(&data, &mut out);
            out.push_str("\"}");
        }
        out.push_str("]}");
        Ok(out)
    }

    /// Put the data into `template`, in place of its one `__DATA__`.
    pub fn to_html(&self, template: &str) -> Result<String, FastError> {
        let (before, after) = template
            .split_once("__DATA__")
            .ok_or(FastError::InvalidOption("the template has no __DATA__"))?;
        Ok([before, &self.to_json()?, after].concat())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn base64_of_known_text() {
        for (text, expected) in [
            ("", ""),
            ("f", "Zg=="),
            ("fo", "Zm8="),
            ("foo", "Zm9v"),
            ("foobar", "Zm9vYmFy"),
        ] {
            let mut out = String::new();
            base64(text.as_bytes(), &mut out);
            assert_eq!(out, expected);
        }
    }

    #[test]
    fn text_cannot_leave_its_string_or_script() {
        assert_eq!(
            json_string("a\"b\\</script>\n"),
            r#""a\"b\\\u003c/script\u003e\u000a""#
        );
    }

    #[test]
    fn quantised_values_stay_within_half_a_code() {
        let values: Vec<f64> = (0..1000).map(|i| (i as f64).sin() * 37.0 - 4.0).collect();
        let (lo, hi, bytes) = quantise(&values).unwrap();
        for (v, code) in values.iter().zip(bytes.chunks(2)) {
            let code = u16::from_le_bytes([code[0], code[1]]);
            let decoded = lo + f64::from(code) * (hi - lo) / 65535.0;
            assert!((decoded - v).abs() <= (hi - lo) / 131070.0 * 1.000_001);
        }
        assert_eq!(quantise(&[2.0, 2.0]).unwrap(), (2.0, 2.0, vec![0; 4]));
        assert!(quantise(&[f64::NAN]).is_err());
    }
}
