# /// script
# dependencies = [
#   "scipy",
#   "numpy",
#   "pandas",
# ]
# ///

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import loadmat

parser = argparse.ArgumentParser(description="Export VFM data from a .mat file to CSV.")
parser.add_argument("input", type=Path, help="source .mat file")
parser.add_argument("output", type=Path, help="output directory")
args = parser.parse_args()

data = loadmat(args.input)

notch_idx = (53, 34)

# Create output directory
output_dir = args.output
output_dir.mkdir(exist_ok=True, parents=True)

# Access coordinate data
data_info = data["dataInfo"][0, 0]
X = data_info["X"]  # Shape: (107, 205)
Y = data_info["Y"]  # Shape: (107, 205)
indexlist = data_info["indexlist"]  # Maps strain points to linear indices

# Access area data
area = data["area"]  # Shape: (107, 205)

print(f"X shape: {X.shape}")
print(f"Y shape: {Y.shape}")
print(f"area shape: {area.shape}")
print(f"indexlist shape: {indexlist.shape}")

# Access strain data
strain = data["deformation"]["strain"][0, 0]
c11 = strain["c11"][0, 0]  # Shape: (16896, 50)
c22 = strain["c22"][0, 0]  # Shape: (16896, 50)
c12 = strain["c12"][0, 0]  # Shape: (16896, 50)

print(f"c11 shape: {c11.shape}")
print(f"c22 shape: {c22.shape}")
print(f"c12 shape: {c12.shape}")

# Flatten indexlist and check if it's 0-based or 1-based
indexlist_flat = indexlist.flatten().astype(int)
print(f"indexlist (original) range: [{indexlist_flat.min()}, {indexlist_flat.max()}]")
print(f"Grid size: {X.size}")

# Try both 0-based and 1-based to see which works
# MATLAB typically uses 1-based, but let's check
if indexlist_flat.min() == 0:
    print("indexlist appears to be 0-based (starts at 0)")
    indexlist_0based = indexlist_flat
else:
    print("indexlist appears to be 1-based (starts at 1), converting...")
    indexlist_0based = indexlist_flat - 1

# Flatten X and Y coordinates for indexing
# Use Fortran-style (column-major) to match MATLAB's linear indexing
X_flat = X.flatten("F")  # Column-major (MATLAB style)
Y_flat = Y.flatten("F")  # Column-major (MATLAB style)

# Verify indexlist is valid
print(
    f"indexlist (0-based) range: [{indexlist_0based.min()}, {indexlist_0based.max()}]"
)
if indexlist_0based.max() >= X.size:
    print(
        f"WARNING: Some indices exceed grid size! Max index: {indexlist_0based.max()}, Grid size: {X.size}"
    )
    # Clamp indices to valid range
    indexlist_0based = np.clip(indexlist_0based, 0, X.size - 1)
    print("Clipped indices to valid range")

# Debug: Check a few sample mappings
print("\nSample mapping check (first 5 points):")
for i in range(min(5, len(indexlist_0based))):
    grid_idx = indexlist_0based[i]
    print(
        f"  Strain point {i} -> Grid index {grid_idx} (X={X_flat[grid_idx]:.3f}, Y={Y_flat[grid_idx]:.3f})"
    )

# Get number of time steps
n_time_steps = c11.shape[1]
print(f"\nExporting {n_time_steps} time steps...")

# Export separate files for each strain component and time step
# Each file preserves the 2D grid structure (107 x 205)
strain_components = {"c11": c11, "c22": c22, "c12": c12}

for comp_name, comp_data in strain_components.items():
    # Create subfolder for this strain component
    comp_dir = output_dir / "strain" / comp_name
    comp_dir.mkdir(exist_ok=True, parents=True)

    for t in range(n_time_steps):
        # Extract strain values for this time step
        strain_t = comp_data[:, t]  # Shape: (16896,)

        # Create array for the full grid (107 x 205 = 21935 points)
        # Initialize with NaN for points not in the strain data
        strain_grid = np.full(X.size, np.nan)

        # Map strain data to grid using indexlist
        # indexlist_0based[i] tells us where in the grid the i-th strain point belongs
        # Use vectorized assignment for efficiency
        valid_mask = (indexlist_0based >= 0) & (indexlist_0based < X.size)
        if not np.all(valid_mask):
            invalid_count = np.sum(~valid_mask)
            print(
                f"Warning: {invalid_count} invalid indices in {comp_name} at time step {t}"
            )
            # Only assign valid indices
            valid_indices = indexlist_0based[valid_mask]
            valid_strain = strain_t[valid_mask]
            strain_grid[valid_indices] = valid_strain
        else:
            # All indices are valid, use vectorized assignment
            strain_grid[indexlist_0based] = strain_t

        # Debug: Verify assignment worked
        if t == 0 and comp_name == "c11":
            non_nan_count = np.sum(~np.isnan(strain_grid))
            print(
                f"\nDebug: Assigned {non_nan_count} non-NaN values to grid (expected {len(strain_t)})"
            )
            # Check a few specific points
            for i in range(min(3, len(indexlist_0based))):
                grid_idx = indexlist_0based[i]
                print(
                    f"  Strain[{i}] = {strain_t[i]:.6f} -> Grid[{grid_idx}] = {strain_grid[grid_idx]:.6f}"
                )

        # Reshape back to 2D grid (107 x 205)
        # Use Fortran order to match the column-major indexing we used
        strain_2d = strain_grid.reshape(X.shape, order="F")

        # Extract point while preserving 2D shape using advanced indexing
        # notch_idx[0] is row, notch_idx[1] is column
        # strain_2d = strain_2d[[notch_idx[0]], [notch_idx[1]]]

        # Export as 2D CSV (preserves grid structure)
        output_file = comp_dir / f"{t}.csv"

        # Replace NaN with empty string for CSV export
        strain_2d_export = np.where(np.isnan(strain_2d), "", strain_2d)

        # Save as CSV with 2D structure preserved
        np.savetxt(output_file, strain_2d_export, delimiter=",", fmt="%s")

        if t % 10 == 0 or t == n_time_steps - 1:
            print(f"  Exported {comp_name} time step {t} to {output_file}")

print(
    f"\nExported {n_time_steps} time steps for each strain component to {output_dir}/"
)

# Export X, Y coordinates and area (2D grids)
np.savetxt(output_dir / "X.csv", X, delimiter=",", fmt="%.6f")
np.savetxt(output_dir / "Y.csv", Y, delimiter=",", fmt="%.6f")
np.savetxt(
    output_dir / "area.csv",
    area,
    delimiter=",",
    fmt="%.6f",
)
print(f"Exported X, Y coordinates and area to {output_dir}/")

# Export FGlob as a single CSV file
FGlob = data["FGlob"]
print(f"\nFGlob shape: {FGlob.shape}")
FGlob_file = output_dir / "FGlob.csv"
pd.DataFrame(FGlob).to_csv(FGlob_file, index=False, header=False)
print(f"Exported FGlob to {FGlob_file}")
