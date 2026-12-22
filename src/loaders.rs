use std::path::Path;

use ndarray::Array2;

pub fn read_2d_array_from_csv(file: &Path) -> Array2<f64> {
    let content = std::fs::read_to_string(file).unwrap();
    // Parse CSV: each line is a row, preserve 2D structure
    let rows: Vec<Vec<f64>> = content
        .lines()
        .map(|line| {
            line.split(',')
                .map(|s| {
                    let s = s.trim();
                    if s.is_empty() {
                        f64::NAN // Use NaN for empty strings
                    } else {
                        s.parse::<f64>().unwrap_or(f64::NAN)
                    }
                })
                .collect()
        })
        .collect();

    // Build 2D array directly from rows
    let ny = rows.len();
    let nx = rows.first().map(|r| r.len()).unwrap_or(0);
    let array = Array2::from_shape_vec((ny, nx), rows.into_iter().flatten().collect()).unwrap();
    array
}

pub fn read_1d_array_from_csv(file: &Path) -> Vec<f64> {
    let content = std::fs::read_to_string(file).unwrap();
    content
        .lines()
        .map(|line| line.parse::<f64>().unwrap())
        .collect()
}
