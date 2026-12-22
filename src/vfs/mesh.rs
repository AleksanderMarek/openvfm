//! Virtual mesh: bilinear elements which carry sensitivity-based virtual fields.
//!
//! After `generateVirtualMesh.m` and `sensitivityVFs.m` in `reference/matlab`.
//! The mesh covers the whole measurement grid, including rows and columns outside
//! the specimen. Elements are rectangles, with node lines on the corners of data
//! cells, so that no data point lies on an element edge.
//!
//! Boundary conditions, for tension along y: the edge at the last grid row is
//! fixed; the edge at the first row, where the force acts, is fixed in x and moves
//! as one in y; the sides are free.
//!
//! # Projection
//! A tensor map `T` becomes the nodal displacements `u` which minimise the sum
//! over all data points of `|B u - T|²`. What the rows of `B` give is chosen with
//! [`Target`]: for small strain e11, e22 and the *engineering* shear 2 e12, against
//! T11, T22 and the tensor component T12; for large deformation the gradient
//! components G11, G12, G21 and G22, each against that of a non-symmetric map.
//! Conditions are built into `B`. Displacements which the data do not determine, in
//! elements without points, take the minimum-norm value, as with a pseudo-inverse.
//!
//! In an element the gradient `G_ij = du_i/dX_j` is linear in the local
//! coordinates `s` (along x) and `r` (along y), both from 0 to 1:
//!
//! ```text
//! G11 = c[0][0] + c[0][1] r,   G12 = c[1][0] + c[1][1] s
//! G21 = c[2][0] + c[2][1] r,   G22 = c[3][0] + c[3][1] s
//! ```
//!
//! so a map enters the projection, and the work of a stress, only through eight
//! [`Moments`] per element. That makes both cheap.

use nalgebra::{DMatrix, SymmetricEigen};

use crate::models::Coords;

/// Coefficients of `[G11, G12, G21, G22]` in one element: constant and slope.
pub type ElementGradient = [[f64; 2]; 4];

/// Sums over the points of an element of `[T11, T12, T21, T22]`, plain and
/// multiplied by the local coordinate which goes with that component
/// (`r, s, r, s`).
pub type Moments = [[f64; 2]; 4];

/// Eigenvalues of the normal matrix below this fraction of the largest are zero.
/// With the benchmark data the smallest real one is 3e-7 of the largest, and the
/// others are rounding errors around 1e-16.
const RANK_TOLERANCE: f64 = 1e-11;

/// What a projection matches to a map.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Target {
    /// e11, e22 and 2 e12, to a symmetric map: Cauchy stress and small strain.
    Strain,
    /// Every component of the gradient, to a map which need not be symmetric: first
    /// Piola-Kirchhoff stress and large deformation.
    Gradient,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MeshError {
    /// Every direction needs at least one element, and more grid lines with data
    /// than elements.
    Size,
    /// Coordinates must increase or decrease steadily along the grid.
    IrregularGrid,
    /// The data points do not determine any displacement.
    NoData,
}

impl std::fmt::Display for MeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::Size => "the virtual mesh needs between 1 element and 1 per data cell each way",
            Self::IrregularGrid => "grid coordinates do not increase or decrease steadily",
            Self::NoData => "no data points in the virtual mesh",
        })
    }
}

impl std::error::Error for MeshError {}

/// Where a point lies: its element, and local coordinates `s`, `r`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Location {
    pub element: usize,
    pub s: f64,
    pub r: f64,
}

pub struct VirtualMesh {
    /// Node lines along x (grid columns) and y (grid rows).
    x: Vec<f64>,
    y: Vec<f64>,
    /// Free degree of freedom behind each degree of freedom, `None` if fixed.
    free: Vec<Option<usize>>,
    nfree: usize,
    rank: usize,
    /// Pseudo-inverse of the normal matrix, over the free degrees of freedom.
    inverse: DMatrix<f64>,
}

impl VirtualMesh {
    /// Mesh of `[along x, along y]` elements over the grid. `points` are the
    /// row-major indices of the data points, which all count equally.
    pub fn new(
        coords: &Coords,
        points: &[usize],
        elements: [usize; 2],
        target: Target,
    ) -> Result<Self, MeshError> {
        let x = seed_nodes(&cell_corners(coords.x.t())?, elements[0])?;
        let y = seed_nodes(&cell_corners(coords.y.view())?, elements[1])?;
        let (free, nfree) = free_dofs(elements);
        let mut mesh = Self {
            x,
            y,
            free,
            nfree,
            rank: 0,
            inverse: DMatrix::zeros(0, 0),
        };
        (mesh.inverse, mesh.rank) = pseudo_inverse(mesh.normal_matrix(coords, points, target))?;
        Ok(mesh)
    }

    pub fn elements(&self) -> [usize; 2] {
        [self.x.len() - 1, self.y.len() - 1]
    }

    pub fn nelements(&self) -> usize {
        (self.x.len() - 1) * (self.y.len() - 1)
    }

    pub fn nnodes(&self) -> usize {
        self.x.len() * self.y.len()
    }

    /// Number of displacements, two per node.
    pub fn ndofs(&self) -> usize {
        2 * self.nnodes()
    }

    /// Number of independent displacements which the data determine.
    pub fn rank(&self) -> usize {
        self.rank
    }

    /// Node at a node column and row. Its displacements are `2 n` and `2 n + 1`.
    pub fn node(&self, column: usize, row: usize) -> usize {
        column * self.y.len() + row
    }

    pub fn node_position(&self, node: usize) -> (f64, f64) {
        (self.x[node / self.y.len()], self.y[node % self.y.len()])
    }

    /// Element which holds (x, y); the nearest one for a point outside.
    pub fn locate(&self, x: f64, y: f64) -> Location {
        let (column, s) = interval(&self.x, x);
        let (row, r) = interval(&self.y, y);
        Location {
            element: row * (self.x.len() - 1) + column,
            s,
            r,
        }
    }

    /// Nodes at (s, r) = (0, 0), (1, 0), (0, 1) and (1, 1), and the element sizes
    /// along `s` and `r`. A size is negative if the coordinate decreases.
    fn element(&self, element: usize) -> ([usize; 4], [f64; 2]) {
        let nx = self.x.len() - 1;
        let (c, r) = (element % nx, element / nx);
        (
            [
                self.node(c, r),
                self.node(c + 1, r),
                self.node(c, r + 1),
                self.node(c + 1, r + 1),
            ],
            [self.x[c + 1] - self.x[c], self.y[r + 1] - self.y[r]],
        )
    }

    /// Gradient of the nodal displacements `u` in one element.
    pub fn gradient(&self, u: &[f64], element: usize) -> ElementGradient {
        let (nodes, [hx, hy]) = self.element(element);
        let mut out = [[0.0; 2]; 4];
        for i in 0..2 {
            let [u00, u10, u01, u11] = nodes.map(|n| u[2 * n + i]);
            let (dx, dy) = ((u10 - u00) / hx, (u01 - u00) / hy);
            out[2 * i] = [dx, (u11 - u01) / hx - dx];
            out[2 * i + 1] = [dy, (u11 - u10) / hy - dy];
        }
        out
    }

    /// Transpose of [`gradient`](Self::gradient): add moments to nodal forces.
    fn add_forces(&self, moments: &Moments, element: usize, forces: &mut [f64]) {
        let (nodes, [hx, hy]) = self.element(element);
        for i in 0..2 {
            let ([x0, xr], [y0, ys]) = (moments[2 * i], moments[2 * i + 1]);
            // Coefficients of u10 - u00, u11 - u01, u01 - u00 and u11 - u10.
            let (a, b) = ((x0 - xr) / hx, xr / hx);
            let (c, d) = ((y0 - ys) / hy, ys / hy);
            for (n, f) in nodes.into_iter().zip([-a - c, a - d, c - b, b + d]) {
                forces[2 * n + i] += f;
            }
        }
    }

    /// Nodal displacements of the virtual fields closest to some maps.
    ///
    /// `moments` holds one [`Moments`] per element for each map, and the result
    /// [`ndofs`](Self::ndofs) values for each.
    pub fn project(&self, moments: &[Moments]) -> Vec<f64> {
        let nmaps = moments.len() / self.nelements();
        let ndofs = self.ndofs();
        let mut forces = DMatrix::zeros(self.nfree, nmaps);
        let mut all = vec![0.0; ndofs];
        for (map, moments) in moments.chunks_exact(self.nelements()).enumerate() {
            all.fill(0.0);
            for (e, m) in moments.iter().enumerate() {
                self.add_forces(m, e, &mut all);
            }
            for (f, free) in all.iter().zip(&self.free) {
                if let Some(free) = free {
                    forces[(*free, map)] += f;
                }
            }
        }
        let solution = &self.inverse * forces;
        let mut out = vec![0.0; nmaps * ndofs];
        for (map, u) in out.chunks_exact_mut(ndofs).enumerate() {
            for (u, free) in u.iter_mut().zip(&self.free) {
                *u = free.map_or(0.0, |free| solution[(free, map)]);
            }
        }
        out
    }

    /// Mean displacement of the loaded edge, positive in the direction of tension.
    pub fn edge_displacement(&self, u: &[f64]) -> f64 {
        let nodes = self.x.len();
        let sum: f64 = (0..nodes).map(|c| u[2 * self.node(c, 0) + 1]).sum();
        sum / nodes as f64 * (self.y[0] - self.y[1]).signum()
    }

    /// `B' B` over the free degrees of freedom.
    fn normal_matrix(&self, coords: &Coords, points: &[usize], target: Target) -> DMatrix<f64> {
        let mut normal = DMatrix::zeros(self.nfree, self.nfree);
        // Sums of 1, s, r, s², s r and r² are all that is needed from the points.
        let mut sums = vec![[0.0; 6]; self.nelements()];
        let nx = coords.shape().1;
        for &g in points {
            let (x, y) = coords.at_point(g / nx, g % nx);
            let Location { element, s, r } = self.locate(x, y);
            for (sum, v) in sums[element]
                .iter_mut()
                .zip([1.0, s, r, s * s, s * r, r * r])
            {
                *sum += v;
            }
        }
        let mut u = vec![0.0; self.ndofs()];
        let mut forces = vec![0.0; self.ndofs()];
        for (e, &[n, s, r, ss, sr, rr]) in sums.iter().enumerate() {
            let nodes = self.element(e).0;
            let dofs = nodes.map(|n| [2 * n, 2 * n + 1]).concat();
            // One column at a time: moments of the field of a unit displacement.
            for &column in &dofs {
                let Some(free_column) = self.free[column] else {
                    continue;
                };
                u[column] = 1.0;
                let [g11, g12, g21, g22] = self.gradient(&u, e);
                u[column] = 0.0;
                let along_r = |g: [f64; 2]| [g[0] * n + g[1] * r, g[0] * r + g[1] * rr];
                let along_s = |g: [f64; 2]| [g[0] * n + g[1] * s, g[0] * s + g[1] * ss];
                let shear = match target {
                    Target::Strain => {
                        // (g12 + g21) + s-slope of g12 + r-slope of g21.
                        let (c, cs, cr) = (g12[0] + g21[0], g12[1], g21[1]);
                        let sum = c * n + cs * s + cr * r;
                        [
                            [sum, c * s + cs * ss + cr * sr],
                            [sum, c * r + cs * sr + cr * rr],
                        ]
                    }
                    Target::Gradient => [along_s(g12), along_r(g21)],
                };
                let moments = [along_r(g11), shear[0], shear[1], along_s(g22)];
                self.add_forces(&moments, e, &mut forces);
                for &row in &dofs {
                    if let Some(free_row) = self.free[row] {
                        normal[(free_row, free_column)] += forces[row];
                    }
                    forces[row] = 0.0;
                }
            }
        }
        normal
    }
}

/// Independent displacement behind each one, and how many there are.
fn free_dofs([nx, ny]: [usize; 2]) -> (Vec<Option<usize>>, usize) {
    // The common y displacement of the loaded edge comes first.
    let mut nfree = 1;
    let mut free = Vec::with_capacity(2 * (nx + 1) * (ny + 1));
    for _column in 0..=nx {
        for row in 0..=ny {
            if row == 0 {
                free.extend([None, Some(0)]);
            } else if row == ny {
                free.extend([None, None]);
            } else {
                free.extend([Some(nfree), Some(nfree + 1)]);
                nfree += 2;
            }
        }
    }
    (free, nfree)
}

fn pseudo_inverse(normal: DMatrix<f64>) -> Result<(DMatrix<f64>, usize), MeshError> {
    let n = normal.nrows();
    let eigen = SymmetricEigen::new(normal);
    let largest = eigen.eigenvalues.max();
    // Also true for NaN.
    if !(largest > 0.0 && largest.is_finite()) {
        return Err(MeshError::NoData);
    }
    let kept: Vec<usize> = (0..n)
        .filter(|&i| eigen.eigenvalues[i] > RANK_TOLERANCE * largest)
        .collect();
    let vectors = eigen.eigenvectors.select_columns(&kept);
    let mut scaled = vectors.clone();
    for (mut column, &i) in scaled.column_iter_mut().zip(&kept) {
        column /= eigen.eigenvalues[i];
    }
    Ok((scaled * vectors.transpose(), kept.len()))
}

/// Boundaries of the data cells along the rows of `grid`.
///
/// Rows without data are filled in, from their neighbours or with the mean pitch.
fn cell_corners(grid: ndarray::ArrayView2<'_, f64>) -> Result<Vec<f64>, MeshError> {
    let known: Vec<(usize, f64)> = grid
        .rows()
        .into_iter()
        .enumerate()
        .filter_map(|(i, row)| {
            let (mut sum, mut count) = (0.0, 0_usize);
            for v in row.iter().filter(|v| v.is_finite()) {
                sum += v;
                count += 1;
            }
            (count > 0).then(|| (i, sum / count as f64))
        })
        .collect();
    let (Some(&first), Some(&last)) = (known.first(), known.last()) else {
        return Err(MeshError::NoData);
    };
    if first.0 == last.0 {
        return Err(MeshError::Size);
    }
    let pitch = (last.1 - first.1) / (last.0 - first.0) as f64;
    let centre = |i: usize| {
        let after = known.partition_point(|k| k.0 < i);
        match (after.checked_sub(1).map(|k| known[k]), known.get(after)) {
            (_, Some(k)) if k.0 == i => k.1,
            (Some(a), Some(b)) => a.1 + (b.1 - a.1) * (i - a.0) as f64 / (b.0 - a.0) as f64,
            (None, Some(b)) => b.1 - pitch * (b.0 - i) as f64,
            (Some(a), None) => a.1 + pitch * (i - a.0) as f64,
            (None, None) => f64::NAN,
        }
    };
    let centres: Vec<f64> = (0..grid.nrows()).map(centre).collect();
    if centres.windows(2).any(|w| (w[1] - w[0]) * pitch <= 0.0) {
        return Err(MeshError::IrregularGrid);
    }
    let n = centres.len();
    let mut corners = Vec::with_capacity(n + 1);
    corners.push(centres[0] - 0.5 * (centres[1] - centres[0]));
    corners.extend(centres.windows(2).map(|w| 0.5 * (w[0] + w[1])));
    corners.push(centres[n - 1] + 0.5 * (centres[n - 1] - centres[n - 2]));
    Ok(corners)
}

/// `n + 1` node positions: evenly spaced, inner ones moved to the nearest corner.
fn seed_nodes(corners: &[f64], n: usize) -> Result<Vec<f64>, MeshError> {
    if n == 0 || n >= corners.len() {
        return Err(MeshError::Size);
    }
    let (first, last) = (corners[0], corners[corners.len() - 1]);
    let inner = &corners[1..corners.len() - 1];
    // With 205 columns and 10 elements, say, every other node falls half-way between
    // two corners. Take the first then, whatever the rounding of the coordinates.
    let tie = 0.01 * ((last - first) / (corners.len() - 1) as f64).abs();
    let mut nodes = vec![first];
    for i in 1..n {
        let even = first + (last - first) * i as f64 / n as f64;
        let distance = |c: &f64| (c - even).abs();
        let nearest = inner.iter().map(distance).fold(f64::INFINITY, f64::min);
        let tied = inner.iter().find(|&c| distance(c) <= nearest + tie);
        nodes.push(*tied.ok_or(MeshError::Size)?);
    }
    nodes.push(last);
    // Two nodes on the same corner would give an element without area.
    if nodes.windows(2).any(|w| w[0] == w[1]) {
        return Err(MeshError::Size);
    }
    Ok(nodes)
}

/// Interval of `nodes` which holds `v`, and the position in it from 0 to 1.
fn interval(nodes: &[f64], v: f64) -> (usize, f64) {
    let ascending = nodes[1] > nodes[0];
    let inner = &nodes[1..nodes.len() - 1];
    let i = inner.partition_point(|&n| if ascending { n <= v } else { n >= v });
    (i, (v - nodes[i]) / (nodes[i + 1] - nodes[i]))
}

#[cfg(test)]
mod tests {
    use ndarray::Array2;

    use super::*;

    /// A tensor map on the grid as moments, for [`VirtualMesh::project`]. The map is
    /// `[T11, T12, T21, T22]`; `points` as in [`VirtualMesh::new`].
    fn moments_of(
        mesh: &VirtualMesh,
        coords: &Coords,
        points: &[usize],
        map: [&Array2<f64>; 4],
    ) -> Vec<Moments> {
        let nx = coords.shape().1;
        let mut out = vec![Moments::default(); mesh.nelements()];
        for &g in points {
            let at = [g / nx, g % nx];
            let Location { element, s, r } = mesh.locate(coords.x[at], coords.y[at]);
            for ((sum, grid), local) in out[element].iter_mut().zip(map).zip([r, s, r, s]) {
                sum[0] += grid[at];
                sum[1] += grid[at] * local;
            }
        }
        out
    }

    /// A plate with a hole and a missing corner, y decreasing with the row.
    fn plate() -> (Coords, Vec<usize>) {
        let (ny, nx) = (40, 31);
        let mut coords = Coords::new(ny, nx);
        let mut points = Vec::new();
        for (i, j) in (0..ny).flat_map(|i| (0..nx).map(move |j| (i, j))) {
            let (x, y) = (0.2 * j as f64 - 1.0, 5.0 - 0.25 * i as f64);
            let hole = (x - 2.0).hypot(y - 0.3) < 1.0;
            // The first column has no data at all.
            if hole || j == 0 {
                coords.set_point(i, j, f64::NAN, f64::NAN);
            } else {
                coords.set_point(i, j, x, y);
                points.push(i * nx + j);
            }
        }
        (coords, points)
    }

    /// Any displacement which satisfies the boundary conditions.
    fn admissible(mesh: &VirtualMesh) -> Vec<f64> {
        let value = |free: usize| (1.7 * free as f64 + 0.4).sin();
        mesh.free.iter().map(|f| f.map_or(0.0, value)).collect()
    }

    fn gradient_grids(mesh: &VirtualMesh, coords: &Coords, u: &[f64]) -> [Array2<f64>; 4] {
        let mut grids: [Array2<f64>; 4] = std::array::from_fn(|_| coords.x.clone());
        for (at, x) in coords.x.indexed_iter().filter(|(_, x)| x.is_finite()) {
            let Location { element, s, r } = mesh.locate(*x, coords.y[at]);
            let c = mesh.gradient(u, element);
            for ((grid, c), local) in grids.iter_mut().zip(c).zip([r, s, r, s]) {
                grid[at] = c[0] + c[1] * local;
            }
        }
        grids
    }

    #[test]
    fn mesh_covers_the_grid_with_nodes_on_cell_corners() {
        let (coords, points) = plate();
        let mesh = VirtualMesh::new(&coords, &points, [4, 5], Target::Strain).unwrap();
        assert_eq!((mesh.elements(), mesh.nnodes()), ([4, 5], 30));
        let close = |a: f64, b: f64| assert!((a - b).abs() < 1e-12, "{a} {b}");
        // The empty first column belongs to the mesh.
        close(mesh.x[0], -1.1);
        close(mesh.x[4], 5.1);
        close(mesh.y[0], 5.125);
        close(mesh.y[5], -4.875);
        for x in &mesh.x[1..4] {
            let cells = (x + 1.1) / 0.2;
            close(cells, cells.round());
        }
        for &g in &points {
            let (x, y) = coords.at_point(g / 31, g % 31);
            let at = mesh.locate(x, y);
            assert!(at.s > 0.0 && at.s < 1.0 && at.r > 0.0 && at.r < 1.0);
        }
    }

    #[test]
    fn projection_recovers_a_field_of_the_mesh() {
        let (coords, points) = plate();
        // Every element holds data, so all displacements are determined.
        let mesh = VirtualMesh::new(&coords, &points, [4, 5], Target::Strain).unwrap();
        assert_eq!(mesh.rank(), mesh.nfree);
        let u = admissible(&mesh);
        let [g11, g12, g21, g22] = gradient_grids(&mesh, &coords, &u);
        // Shear is matched to engineering shear.
        let shear = &g12 + &g21;
        let moments = moments_of(&mesh, &coords, &points, [&g11, &shear, &shear, &g22]);
        for (a, b) in mesh.project(&moments).iter().zip(&u) {
            assert!((a - b).abs() < 1e-10, "{a} {b}");
        }
    }

    #[test]
    fn projection_satisfies_boundary_conditions() {
        let (coords, points) = plate();
        // More elements than the hole can fill: some displacements are free.
        let mesh = VirtualMesh::new(&coords, &points, [12, 16], Target::Strain).unwrap();
        assert!(mesh.rank() < mesh.nfree);
        let map = coords.x.mapv(|x| (3.0 * x).cos());
        let other = coords.y.mapv(|y| (2.0 * y).sin() + 1.0);
        let moments = moments_of(&mesh, &coords, &points, [&map, &other, &other, &map]);
        let u = mesh.project(&moments);
        let top = u[2 * mesh.node(0, 0) + 1];
        assert!(top.abs() > 1e-3);
        for column in 0..=12 {
            let (first, last) = (mesh.node(column, 0), mesh.node(column, 16));
            assert_eq!((u[2 * first], u[2 * first + 1]), (0.0, top));
            assert_eq!((u[2 * last], u[2 * last + 1]), (0.0, 0.0));
        }
        // y decreases with the row, so tension moves the first row up.
        assert!((mesh.edge_displacement(&u) - top).abs() < 1e-14);
        assert!(u.iter().all(|v| v.is_finite()));
    }

    #[test]
    fn uniform_stress_is_in_equilibrium_with_any_field() {
        // A full plate, both ways round: work = s22 * width * edge displacement.
        for up in [1.0, -1.0] {
            let mut coords = Coords::new(30, 20);
            for (i, j) in (0..30).flat_map(|i| (0..20).map(move |j| (i, j))) {
                coords.set_point(i, j, 0.1 * j as f64, up * 0.1 * i as f64);
            }
            let points: Vec<usize> = (0..600).collect();
            let mesh = VirtualMesh::new(&coords, &points, [4, 5], Target::Strain).unwrap();
            let u = admissible(&mesh);
            let g22 = &gradient_grids(&mesh, &coords, &u)[3];
            let internal = 150.0 * g22.sum() * 0.01;
            let external = 150.0 * 2.0 * mesh.edge_displacement(&u);
            assert!(external.abs() > 1.0);
            assert!(
                (internal / external - 1.0).abs() < 1e-12,
                "{internal} {external}"
            );
        }
    }

    #[test]
    fn unusable_input_is_an_error() {
        let (coords, points) = plate();
        let new = |points: &[usize], elements| {
            VirtualMesh::new(&coords, points, elements, Target::Strain).err()
        };
        assert_eq!(new(&points, [0, 5]), Some(MeshError::Size));
        assert_eq!(new(&points, [4, 50]), Some(MeshError::Size));
        assert_eq!(new(&[], [4, 5]), Some(MeshError::NoData));
        let mut folded = Coords::new(40, 31);
        folded.x.assign(&coords.x);
        folded.y.fill(1.0);
        let folded = VirtualMesh::new(&folded, &points, [4, 5], Target::Strain).err();
        assert_eq!(folded, Some(MeshError::IrregularGrid));
    }
}
