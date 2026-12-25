//! From files to the input of the solver, and the `Problem` made of it.

use std::error::Error;
use std::path::Path;

use ndarray::{Array2, s};

use vfm_rust::fast::{FastError, Problem};
use vfm_rust::io::datasets::{
    DataKind, DisplacementTest, Formulation, Measurements, coords_and_force,
    deformation_from_folder,
};
use vfm_rust::models::Coords;
use vfm_rust::reference::kinematics;
use vfm_rust::strain::bending::BendingFound;
use vfm_rust::strain::displacement::{
    DisplacementError, Displacements, GradientOptions, SpecimenFields, Trim, kept_ranges,
    specimen_fields, without_ends,
};
use vfm_rust::strain::load_steps;
use vfm_rust::strain::local_fit::{
    FitOptions, LocalFit, fitted_fields, fitted_fields_at_edges, fitted_fields_by_edge,
};
use vfm_rust::strain::modes::{Modes, ModesFound, keep_modes};
use vfm_rust::{Force, GradientSeries, TimeSeries, VirtualGradient};

use super::fit::time;
use super::materials::Material;
use super::options::Options;
use super::sources::{MechanicalTest, Method, Raw, Source};

/// The strain measure of a formulation, over the whole test.
pub(super) enum Kinematics {
    SmallStrain(TimeSeries),
    LargeDeformation(GradientSeries),
}

/// Input of the solver.
pub(super) struct Input {
    pub(super) coords: Coords,
    pub(super) force: Force,
    pub(super) kinematics: Kinematics,
}

impl Input {
    /// The load steps `steps` alone. `None` if one is not there.
    pub(super) fn at_steps(&self, steps: &[usize]) -> Option<Self> {
        let kinematics = match &self.kinematics {
            Kinematics::SmallStrain(e) => Kinematics::SmallStrain(TimeSeries {
                time_steps: load_steps::select(&e.time_steps, steps)?,
                shape: e.shape,
            }),
            Kinematics::LargeDeformation(f) => Kinematics::LargeDeformation(GradientSeries {
                time_steps: load_steps::select(&f.time_steps, steps)?,
                shape: f.shape,
            }),
        };
        let Coords { x, y, area } = &self.coords;
        Some(Self {
            coords: Coords::from_arrays(x.clone(), y.clone(), area.clone()),
            force: Force::from_vec(load_steps::select(&self.force.values, steps)?),
            kinematics,
        })
    }

    /// The rows and columns of `trim` alone, as for displacements, where F is calculated
    /// on the whole grid and then cut.
    fn trimmed(mut self, trim: &Trim) -> Result<Self, DisplacementError> {
        let (rows, cols) = kept_ranges(Some(trim), self.coords.shape())?;
        let cut = |a: &mut Array2<f64>| *a = a.slice(s![rows.clone(), cols.clone()]).to_owned();
        let shape = (rows.len(), cols.len());
        let Coords { x, y, area } = &mut self.coords;
        [x, y, area].into_iter().for_each(cut);
        match &mut self.kinematics {
            Kinematics::SmallStrain(e) => {
                for t in &mut e.time_steps {
                    [&mut t.c11, &mut t.c22, &mut t.c12]
                        .into_iter()
                        .for_each(cut);
                }
                e.shape = shape;
            }
            Kinematics::LargeDeformation(f) => {
                for t in &mut f.time_steps {
                    let parts = [&mut t.c11, &mut t.c12, &mut t.c21, &mut t.c22];
                    parts.into_iter().for_each(cut);
                }
                f.shape = shape;
            }
        }
        Ok(self)
    }

    fn shape(&self) -> ((usize, usize), usize) {
        match &self.kinematics {
            Kinematics::SmallStrain(e) => (e.shape, e.ntime()),
            Kinematics::LargeDeformation(f) => (f.shape, f.ntime()),
        }
    }

    /// Uniform tension over the ROI height, with unit virtual displacement.
    pub(super) fn uniform_gradient(&self) -> VirtualGradient {
        let (shape, ntime) = self.shape();
        VirtualGradient::uniform_tension(shape, ntime, self.coords.calc_roi_height())
    }
}

/// F or strain, as asked. If nothing was asked for, large deformation reads `F/` and
/// small strain `strain/`, or `F/` where there is no `strain/`.
fn prepared_data(folder: &Path, asked: Option<DataKind>, formulation: Formulation) -> DataKind {
    asked.unwrap_or_else(|| {
        let strain_alone = folder.join("strain").is_dir() || !folder.join("F").is_dir();
        match formulation {
            Formulation::SmallStrain if strain_alone => DataKind::Strain,
            _ => DataKind::Deformation,
        }
    })
}

fn load(
    folder: &Path,
    data: DataKind,
    trim: Option<&Trim>,
    formulation: Formulation,
) -> Result<Input, Box<dyn Error + Send + Sync>> {
    let input = match formulation {
        Formulation::SmallStrain => {
            let data = match data {
                DataKind::Deformation => Measurements::from_deformation(folder),
                _ => Measurements::from_strain(folder),
            }?;
            Input {
                coords: data.coords,
                force: data.force,
                kinematics: Kinematics::SmallStrain(data.strain),
            }
        }
        Formulation::LargeDeformation => {
            if data == DataKind::Strain {
                return Err(format!(
                    "{}: large deformation needs F, and strain/ has no rotation: use --from F",
                    folder.display()
                )
                .into());
            }
            let (coords, force) = coords_and_force(folder)?;
            let deformation = deformation_from_folder(folder, &coords, &force)?;
            Input {
                coords,
                force,
                kinematics: Kinematics::LargeDeformation(deformation),
            }
        }
    };
    match trim {
        Some(trim) => Ok(input
            .trimmed(trim)
            .map_err(|e| format!("{}: {e}", folder.display()))?),
        None => Ok(input),
    }
}

/// What the way from displacements to the input showed.
pub(super) struct FieldsFound {
    pub(super) dropped: Vec<(usize, usize)>,
    /// Area times thickness of the dropped points, in mm³, and as a part of the whole.
    pub(super) dropped_area: (f64, f64),
    pub(super) modes: Option<ModesFound>,
    /// Whether the data have the displacement out of the plane.
    pub(super) has_uz: bool,
    pub(super) bending: Option<BendingFound>,
}

/// Deformation gradient, areas and, for small strain, the strain.
fn fields(
    raw: &Raw,
    test: &DisplacementTest,
    formulation: Formulation,
) -> Result<(Input, FieldsFound), DisplacementError> {
    let measured = &test.measured;
    let trim = if raw.ends > 0 {
        Some(without_ends(&measured.x, raw.trim.as_ref(), raw.ends)?)
    } else {
        raw.trim.clone()
    };
    let (specimen, modes): (SpecimenFields, _) = match raw.method {
        Method::Gaussian { smoothing, spacing } => {
            let options = GradientOptions {
                smoothing,
                spacing,
                trim,
                bending: raw.bending,
            };
            let mut specimen = specimen_fields(measured, raw.thickness, &options)?;
            let modes = raw
                .modes
                .map(|modes| keep_modes(&mut specimen.deformation, modes))
                .transpose()?;
            (specimen, modes)
        }
        Method::Linear { sigma } => {
            let options = FitOptions {
                fit: LocalFit::linear(sigma),
                modes: raw.modes.unwrap_or(Modes::All),
                trim,
                bending: raw.bending,
            };
            let (specimen, modes) = fitted_fields(measured, raw.thickness, &options)?;
            (specimen, Some(modes))
        }
        Method::Quadratic { sigma } => {
            let modes = raw.modes.unwrap_or(Modes::All);
            let (specimen, modes) =
                fitted_fields_at_edges(measured, raw.thickness, sigma, modes, trim, raw.bending)?;
            (specimen, Some(modes))
        }
        Method::ByEdge { sigma } => {
            let modes = raw.modes.unwrap_or(Modes::All);
            let (specimen, modes) =
                fitted_fields_by_edge(measured, raw.thickness, sigma, modes, trim, raw.bending)?;
            (specimen, Some(modes))
        }
    };
    let found = FieldsFound {
        dropped_area: specimen.dropped_area(),
        dropped: specimen.dropped,
        modes,
        has_uz: measured.uz.is_some(),
        bending: specimen.bending,
    };
    let kinematics = match formulation {
        Formulation::SmallStrain => {
            Kinematics::SmallStrain(kinematics::spatial_log_strain(&specimen.deformation))
        }
        Formulation::LargeDeformation => Kinematics::LargeDeformation(specimen.deformation),
    };
    let input = Input {
        coords: specimen.coords,
        force: Force::from_vec(test.force.values.clone()),
        kinematics,
    };
    Ok((input, found))
}

fn load_displacements(raw: &Raw) -> Result<DisplacementTest, Box<dyn Error>> {
    let mut test = match &raw.dataset {
        Some(dataset) => dataset.load(),
        None => DisplacementTest::from_folder(&raw.folder),
    }?;
    if let Some(folder) = &raw.unloaded {
        let unloaded = Displacements::from_folder(folder)?;
        let subtracted = test.measured.subtract_unloaded(&unloaded);
        subtracted.map_err(|e| format!("{}: {e}", folder.display()))?;
    }
    Ok(test)
}

/// The input of the solver, and the times to get it.
pub(super) struct Loaded {
    pub(super) input: Input,
    pub(super) load: (f64, f64),
    /// What the input was made from.
    pub(super) data: DataKind,
    /// The trim which cut F or strain.
    pub(super) trim: Option<Trim>,
    /// Only for displacements.
    pub(super) fields: Option<(FieldsFound, (f64, f64))>,
}

fn read_prepared(
    folder: &Path,
    asked: Option<DataKind>,
    trim: Option<&Trim>,
    formulation: Formulation,
    repeats: usize,
) -> Result<Loaded, Box<dyn Error>> {
    let data = prepared_data(folder, asked, formulation);
    let loaded =
        time(repeats, || load(folder, data, trim, formulation)).map_err(|e| e as Box<dyn Error>)?;
    Ok(Loaded {
        input: loaded.result,
        load: (loaded.min, loaded.median),
        data,
        trim: trim.cloned(),
        fields: None,
    })
}

pub(super) fn read(
    source: &Source,
    formulation: Formulation,
    repeats: usize,
) -> Result<Loaded, Box<dyn Error>> {
    match source {
        Source::Prepared(dataset) => {
            // For its message if the dataset is missing.
            if !dataset.path().is_dir() {
                dataset.load()?;
            }
            let (path, data) = (dataset.path(), Some(dataset.data));
            read_prepared(&path, data, None, formulation, repeats)
        }
        Source::PreparedFolder(folder) => {
            let trim = folder.trim.as_ref();
            read_prepared(&folder.path, folder.data, trim, formulation, repeats)
        }
        Source::Displacements(raw) => {
            let test = time(repeats, || load_displacements(raw))?;
            let input = time(repeats, || fields(raw, &test.result, formulation))?;
            let (min, median) = (input.min, input.median);
            let (input, found) = input.result;
            Ok(Loaded {
                input,
                load: (test.min, test.median),
                data: DataKind::Displacements,
                trim: None,
                fields: Some((found, (min, median))),
            })
        }
    }
}

/// With the uniform field, and turned into material axes if the material has any.
pub(super) fn prepare<M: Material>(
    test: &MechanicalTest,
    input: &Input,
    options: &Options,
) -> Result<Problem, FastError> {
    let elasticity = test.source.elasticity();
    let fields = [input.uniform_gradient()];
    let (area, force) = (&input.coords.area, &input.force);
    let problem = match &input.kinematics {
        Kinematics::SmallStrain(e) => Problem::small_strain(elasticity, e, &fields, area, force),
        Kinematics::LargeDeformation(f) => {
            Problem::large_deformation(elasticity, f, &fields, area, force)
        }
    }?;
    let problem = problem.with_unloading(options.unloading);
    match test.angle {
        Some(angle) if M::ANISOTROPIC => problem.with_material_angle(angle),
        _ => Ok(problem),
    }
}
