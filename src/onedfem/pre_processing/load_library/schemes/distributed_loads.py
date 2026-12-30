"""Distributed loads of the deflection tables: uniform, triangular and parabolic, written as load files."""

import os

import numpy as np

# Load file name to load type
LOAD_PROFILES = {
    "load_udl": "udl",
    "load_triangular": "triangular",
    "load_parabolic": "parabolic"
}

# Where the load files go, from the repository root
OUTPUT_DIRECTORY = "src/onedfem/pre_processing/load_library/load_profiles/deflection_tables/distributed_loads"


def roark_load_intensity(x: np.ndarray, L: float, w: float, load_type: str) -> tuple[np.ndarray, str]:
    """
    Returns q(x) for the chosen load type (UDL, triangular, parabolic),
    with maximum at x = L (right-hand side).
    """
    if load_type == "udl":
        # Uniformly Distributed Load (UDL) remains constant
        return w * np.ones_like(x), "q(x) = w"
    elif load_type == "triangular":
        # Linearly increasing load: q(x) = w_max * (x / L)
        return w * (x / L), "q(x) = w * (x/L)"
    elif load_type == "parabolic":
        # Quadratically increasing load: q(x) = w_max * (x / L)^2
        return w * (x / L)**2, "q(x) = w * (x/L)^2"
    else:
        raise ValueError("Invalid load_type. Must be 'udl', 'triangular', or 'parabolic'.")


# Function to format values and remove negative zero
def clean_float(value):
    """Formats float values and prevents negative zero."""
    return f"{value:.6f}".replace("-0.000000", "0.000000")

# Function to save load data in the required format
def save_load_file(filename, x_vals, w_x, load_type, formula):
    """Saves the distributed load data in the required format with a labeled header."""
    with open(filename, "w") as f:
        # Write file header with load type and formula
        f.write(f"# Load Type: {load_type.upper()}\n")
        f.write(f"# Load Formula: {formula}\n")
        f.write("[Distributed load]\n")
        f.write(f"{'[x]':>12} {'[y]':>12} {'[z]':>12} {'[F_x]':>12} {'[F_y]':>12} {'[F_z]':>12} {'[M_x]':>12} {'[M_y]':>12} {'[M_z]':>12}\n")

        for i in range(len(x_vals)):
            # Distributed force components
            F_x, F_y, F_z = 0.0, -w_x[i], 0.0  # Only F_y is nonzero

            # Moment components (set to zero, FEM solver computes internal moments)
            M_x, M_y, M_z = 0.0, 0.0, 0.0

            # Write the formatted line with proper spacing
            f.write(f"{clean_float(x_vals[i]):>12} {'0.000000':>12} {'0.000000':>12} {clean_float(F_x):>12} {clean_float(F_y):>12} {clean_float(F_z):>12} {clean_float(M_x):>12} {clean_float(M_y):>12} {clean_float(M_z):>12}\n")


def write_distributed_load_files(
    output_dir: str = OUTPUT_DIRECTORY, L: float = 2.0, w_max: float = 500, num_points: int = 30
) -> None:
    """Write one load file per profile to ``output_dir``: beam length ``L`` (m), largest load ``w_max`` (N/m)."""
    os.makedirs(output_dir, exist_ok=True)
    x_vals = np.linspace(0, L, num_points)
    for filename, load_type in LOAD_PROFILES.items():
        w_x, formula = roark_load_intensity(x_vals, L, w_max, load_type)
        save_load_file(os.path.join(output_dir, f"{filename}.txt"), x_vals, w_x, load_type, formula)
    print("Load files successfully generated in:", output_dir)


if __name__ == "__main__":
    write_distributed_load_files()
