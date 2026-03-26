#!/usr/bin/env python3
"""Plot velocity-dependent RDF output from LAMMPS compute rdf/velocity.

Reads fix ave/time output files produced by the proton plasma example
(in.proton_plasma_rdfv) and generates three diagnostic plots:

  1. 2D heatmap of g(r|v): radial distance vs speed
  2. g(r) for selected velocity slices overlaid with standard g(r)
  3. Coordination number vs speed at the first-neighbor-shell distance

Usage:
    python3 plot_rdfv.py [--rdfv FILE] [--rdf FILE] [--nbin-r N] [--nbin-v N]

Defaults match the proton plasma example (50 radial bins, 14 speed bins).
"""

import argparse
import sys

import matplotlib.pyplot as plt
import numpy as np


def parse_ave_time(filename):
    """Parse a LAMMPS fix ave/time vector-mode output file.

    Returns the time-averaged data from the last block as a 2D numpy array
    (rows x columns), skipping the row-index column.
    """
    rows = []
    ncols = None
    with open(filename) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split()
            # Block header: "timestep nrows" (2 fields)
            if len(fields) == 2 and ncols != 2:
                rows = []
                continue
            # Data row: index col0 col1 ...
            vals = [float(x) for x in fields]
            if ncols is None:
                ncols = len(vals)
            rows.append(vals[1:])  # drop leading row index
    return np.array(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--rdfv", default="proton_rdfv.dat",
                        help="rdf/velocity output file (default: proton_rdfv.dat)")
    parser.add_argument("--rdf", default="proton_rdf.dat",
                        help="standard rdf output file (default: proton_rdf.dat)")
    parser.add_argument("--nbin-r", type=int, default=50,
                        help="number of radial bins (default: 50)")
    parser.add_argument("--nbin-v", type=int, default=14,
                        help="number of speed bins (default: 14)")
    args = parser.parse_args()

    nbin_r = args.nbin_r
    nbin_v = args.nbin_v

    # --- Load rdf/velocity data ---
    try:
        data = parse_ave_time(args.rdfv)
    except FileNotFoundError:
        sys.exit(f"Error: cannot open {args.rdfv}. Run in.proton_plasma_rdfv first.")

    if data.shape[0] != nbin_r * nbin_v:
        sys.exit(f"Error: expected {nbin_r * nbin_v} rows, got {data.shape[0]}. "
                 f"Check --nbin-r and --nbin-v.")

    # Columns: r, v, g(r|v), coord(r|v) [for first pair]
    r_flat = data[:, 0]
    v_flat = data[:, 1]
    g_flat = data[:, 2]
    coord_flat = data[:, 3]

    # Reshape into 2D grids (row = radial bin, col = speed bin)
    r_vals = r_flat.reshape(nbin_r, nbin_v)[:, 0]
    v_vals = v_flat.reshape(nbin_r, nbin_v)[0, :]
    g_grid = g_flat.reshape(nbin_r, nbin_v)
    coord_grid = coord_flat.reshape(nbin_r, nbin_v)

    # --- Load standard g(r) for comparison ---
    rdf_std = None
    try:
        rdf_data = parse_ave_time(args.rdf)
        # Columns: r, g(r), coord(r) [for first pair]
        rdf_std = rdf_data[:, :2]  # r, g(r)
    except (FileNotFoundError, IndexError):
        print(f"Warning: could not load {args.rdf}, skipping standard g(r) overlay.")

    fig, axes = plt.subplots(1, 3, figsize=(16, 5))

    # --- Plot 1: 2D heatmap of g(r|v) ---
    ax = axes[0]
    # Use bin edges for pcolormesh
    dr = r_vals[1] - r_vals[0] if len(r_vals) > 1 else r_vals[0]
    dv = v_vals[1] - v_vals[0] if len(v_vals) > 1 else v_vals[0]
    r_edges = np.append(r_vals - dr / 2, r_vals[-1] + dr / 2)
    v_edges = np.append(v_vals - dv / 2, v_vals[-1] + dv / 2)
    pcm = ax.pcolormesh(r_edges, v_edges, g_grid.T, shading="flat", cmap="viridis")
    fig.colorbar(pcm, ax=ax, label="g(r|v)")
    ax.set_xlabel(r"r ($\AA$)")
    ax.set_ylabel(r"speed ($\AA$/ps)")
    ax.set_title("Velocity-dependent RDF")

    # --- Plot 2: g(r) slices at selected speeds + standard g(r) ---
    ax = axes[1]
    # Pick low / mid / high velocity slices
    slice_indices = [1, nbin_v // 2, nbin_v - 2]
    for idx in slice_indices:
        if 0 <= idx < nbin_v:
            ax.plot(r_vals, g_grid[:, idx], label=f"v = {v_vals[idx]:.0f} $\\AA$/ps")
    if rdf_std is not None:
        ax.plot(rdf_std[:, 0], rdf_std[:, 1], "k--", linewidth=2, label="g(r) standard")
    ax.set_xlabel(r"r ($\AA$)")
    ax.set_ylabel("g(r|v)")
    ax.set_title("RDF by velocity slice")
    ax.legend(fontsize=8)
    ax.set_ylim(bottom=0)

    # --- Plot 3: Coordination number vs speed at first-neighbor shell ---
    ax = axes[2]
    # Find radial bin nearest to the first peak of g(r)
    # Use the middle third of radial range to avoid edge effects
    search_start = nbin_r // 6
    search_end = nbin_r // 2
    g_avg_over_v = np.mean(g_grid, axis=1)
    peak_region = g_avg_over_v[search_start:search_end]
    if np.max(peak_region) > 0:
        ir_peak = search_start + np.argmax(peak_region)
    else:
        ir_peak = nbin_r // 4  # fallback
    r_peak = r_vals[ir_peak]

    ax.plot(v_vals, coord_grid[ir_peak, :], "o-")
    ax.set_xlabel(r"speed ($\AA$/ps)")
    ax.set_ylabel(f"coord number at r = {r_peak:.1f} $\\AA$")
    ax.set_title("Coordination vs speed")

    plt.tight_layout()
    plt.savefig("proton_rdfv_plots.png", dpi=150)
    print("Saved proton_rdfv_plots.png")
    plt.show()


if __name__ == "__main__":
    main()
