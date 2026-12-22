#!/usr/bin/env python3
"""
Density-based tissue/background filtering for Seq-Scope-X data
that uses a barcodes.tsv + rowsums.csv format (no transcript-level file).

Works the same as density_filter.py but computes density from spot-level
UMI counts instead of individual transcripts:
1. Read barcodes file → barcode to (X, Y) coordinate mapping
2. Read rowsums CSV → barcode to total UMI count
3. Merge on barcode
4. Bin spots into a square grid, sum total UMIs per cell
5. Fit a 2-component Gaussian mixture model on log-transformed densities
6. Classify grid cells as tissue (high density) or background (low density)
7. Remove small isolated tissue regions
8. Filter rowsums CSV to only in-tissue spots

Usage:
    python density_filter_barcodes.py <barcodes.tsv> <rowsums.csv> [options]

Example:
    python density_filter_barcodes.py \\
        GSM9460488_Seq-Scope-X-Liver-barcodes.tsv \\
        ../Stats_files/GSM9460488_Seq-Scope-X-Liver_rowsums.csv \\
        --plot

Inputs:
    barcodes.tsv: whitespace/tab-separated, no header
                  column 0 = barcode, column 5 = X, column 6 = Y
                  (override with --barcode-col, --x-col, --y-col)
    rowsums.csv:  comma-separated with columns barcode, total, n

Output:
    <out-dir>/<rowsums_basename>_density_filtered.csv
    <out-dir>/<rowsums_basename>_density_plot.png  (with --plot)

Requirements: numpy, pandas, scipy, matplotlib
"""

import sys
import os
import argparse
import numpy as np
import pandas as pd
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm

CHUNK_SIZE = 1_000_000


def fit_gmm_2comp(data, max_iter=100, tol=1e-6):
    """Fit a 2-component Gaussian mixture model using EM.

    Returns (means, variances, weights).
    Component 0 = lower mean (background), component 1 = higher mean (tissue).
    """
    data = np.asarray(data, dtype=float).flatten()
    n = len(data)

    med = np.median(data)
    low = data[data < med]
    high = data[data >= med]

    mu0 = low.mean() if len(low) > 0 else data.min()
    mu1 = high.mean() if len(high) > 0 else data.max()
    var0 = low.var() + 1e-6 if len(low) > 0 else 1.0
    var1 = high.var() + 1e-6 if len(high) > 0 else 1.0
    w0 = len(low) / n if len(low) > 0 else 0.5
    w1 = 1.0 - w0

    for _ in range(max_iter):
        p0 = w0 * np.exp(-0.5 * (data - mu0)**2 / var0) / np.sqrt(2 * np.pi * var0)
        p1 = w1 * np.exp(-0.5 * (data - mu1)**2 / var1) / np.sqrt(2 * np.pi * var1)
        total = p0 + p1 + 1e-300
        r0 = p0 / total
        r1 = p1 / total

        N0 = r0.sum()
        N1 = r1.sum()
        mu0_new = (r0 * data).sum() / (N0 + 1e-10)
        mu1_new = (r1 * data).sum() / (N1 + 1e-10)
        var0_new = (r0 * (data - mu0_new)**2).sum() / (N0 + 1e-10) + 1e-6
        var1_new = (r1 * (data - mu1_new)**2).sum() / (N1 + 1e-10) + 1e-6
        w0_new = N0 / n
        w1_new = N1 / n

        if abs(mu0_new - mu0) < tol and abs(mu1_new - mu1) < tol:
            break
        mu0, mu1 = mu0_new, mu1_new
        var0, var1 = var0_new, var1_new
        w0, w1 = w0_new, w1_new

    if mu0 > mu1:
        mu0, mu1 = mu1, mu0
        var0, var1 = var1, var0
        w0, w1 = w1, w0

    return np.array([mu0, mu1]), np.array([var0, var1]), np.array([w0, w1])


def main():
    parser = argparse.ArgumentParser(
        description="Density-based tissue/background filtering from "
                    "barcodes.tsv + rowsums.csv")
    parser.add_argument("barcodes", help="barcodes TSV (no header)")
    parser.add_argument("rowsums", help="rowsums CSV (barcode, total, n)")
    parser.add_argument("--barcode-col", type=int, default=0,
                        help="column index for barcode (default: 0)")
    parser.add_argument("--x-col", type=int, default=5,
                        help="column index for X coordinate (default: 5)")
    parser.add_argument("--y-col", type=int, default=6,
                        help="column index for Y coordinate (default: 6)")
    parser.add_argument("--sep", default=None,
                        help="column separator in barcodes file (default: "
                             "auto-detect tab vs whitespace)")
    parser.add_argument("--grid-size", type=float, default=None,
                        help="grid cell width in coordinate units (default: "
                             "auto-detect from data)")
    parser.add_argument("--strictness", type=float, default=0.6,
                        help="threshold position between GMM components: "
                             "0.0 = lenient, 0.5 = midpoint, "
                             "1.0 = strict, >1.0 = very strict (default: 0.6)")
    parser.add_argument("--min-cells", type=int, default=10,
                        help="minimum tissue region size in grid cells "
                             "(default: 10)")
    parser.add_argument("--out-dir", default="./filter",
                        help="output directory (default: ./filter)")
    parser.add_argument("--plot", action="store_true",
                        help="save diagnostic plot")
    args = parser.parse_args()

    # ---- Detect separator ----------------------------------------------
    if args.sep is None:
        with open(args.barcodes, "r") as f:
            first_line = f.readline()
        if "\t" in first_line:
            sep = "\t"
        else:
            sep = r"\s+"
    else:
        sep = args.sep

    usecols = [args.barcode_col, args.x_col, args.y_col]
    col_names = ["barcode", "X", "Y"]

    # ---- Load barcodes file (chunked) -----------------------------------
    print(f"Loading barcodes from {args.barcodes} ...")
    parts = []
    n_barcodes = 0
    for chunk in pd.read_csv(args.barcodes, sep=sep, header=None,
                             usecols=usecols, names=col_names,
                             chunksize=CHUNK_SIZE,
                             dtype={"barcode": str, "X": np.float64,
                                    "Y": np.float64}):
        parts.append(chunk)
        n_barcodes += len(chunk)
        if n_barcodes % (CHUNK_SIZE * 5) == 0:
            print(f"  ... {n_barcodes:,} barcodes read")

    df_bc = pd.concat(parts, ignore_index=True)
    print(f"  {len(df_bc):,} barcodes loaded")

    # ---- Load rowsums CSV -----------------------------------------------
    print(f"Loading rowsums from {args.rowsums} ...")
    df_rs = pd.read_csv(args.rowsums)
    print(f"  {len(df_rs):,} spots")

    # ---- Merge barcodes with rowsums ------------------------------------
    print("Merging barcodes with rowsums ...")
    df = df_bc.merge(df_rs, on="barcode", how="inner")
    print(f"  {len(df):,} spots with coordinates and counts")

    # Drop spots with missing coordinates
    n_before = len(df)
    df = df.dropna(subset=["X", "Y"])
    if len(df) < n_before:
        print(f"  Dropped {n_before - len(df):,} spots with missing coordinates")

    x_all = df["X"].values
    y_all = df["Y"].values
    totals = df["total"].values.astype(np.float64)

    # ---- Grid setup -----------------------------------------------------
    x_min, x_max = x_all.min(), x_all.max()
    y_min, y_max = y_all.min(), y_all.max()

    if args.grid_size is not None:
        grid = args.grid_size
    else:
        # Auto-detect: target ~300 cells along longest dimension
        max_range = max(x_max - x_min, y_max - y_min)
        grid = max_range / 300.0
        print(f"  Auto-detected grid size: {grid:.1f} coordinate units")

    # Pad by one grid cell
    x_min -= grid
    x_max += grid
    y_min -= grid
    y_max += grid

    nx = int(np.ceil((x_max - x_min) / grid))
    ny = int(np.ceil((y_max - y_min) / grid))
    print(f"  Grid: {nx} x {ny} cells, {grid:.1f} units each")

    # ---- Bin spots into grid, sum total UMIs per cell -------------------
    print("Binning spots into grid ...")
    ix = ((x_all - x_min) / grid).astype(np.int64)
    iy = ((y_all - y_min) / grid).astype(np.int64)
    ix = np.clip(ix, 0, nx - 1)
    iy = np.clip(iy, 0, ny - 1)

    flat = ix * ny + iy
    density = np.bincount(flat, weights=totals, minlength=nx * ny)
    density = density.reshape(nx, ny)

    n_nonzero = (density > 0).sum()
    print(f"  {n_nonzero:,} grid cells with UMIs, "
          f"{nx * ny - n_nonzero:,} empty")

    # ---- Fit 2-component GMM on log-transformed densities ---------------
    densities_nz = density[density > 0]
    log_dens = np.log2(densities_nz + 1)

    means, variances, weights = fit_gmm_2comp(log_dens)

    threshold_log = means[0] + args.strictness * (means[1] - means[0])
    threshold_count = 2 ** threshold_log - 1

    print(f"  GMM means (log2): background={means[0]:.2f}, "
          f"tissue={means[1]:.2f}")
    print(f"  Strictness: {args.strictness} "
          f"(0=lenient, 0.5=midpoint, 1.0=strict)")
    print(f"  Density threshold: {threshold_count:.1f} UMIs/cell")

    # ---- Classify grid cells --------------------------------------------
    tissue_mask = density > threshold_count

    # ---- Remove small isolated tissue regions ---------------------------
    labeled, n_regions = ndimage.label(tissue_mask)
    sizes = ndimage.sum(np.ones_like(labeled), labeled,
                        range(1, n_regions + 1))

    removed = 0
    for i in range(1, n_regions + 1):
        if sizes[i - 1] < args.min_cells:
            tissue_mask[labeled == i] = False
            removed += 1

    n_tissue = tissue_mask.sum()
    print(f"  Removed {removed} small regions (< {args.min_cells} cells)")
    print(f"  Tissue cells: {n_tissue:,} / {nx * ny:,}")

    # ---- Filter rowsums -------------------------------------------------
    spot_in_tissue = tissue_mask[ix, iy]

    n_kept = spot_in_tissue.sum()
    n_removed_spots = len(df) - n_kept
    pct = 100.0 * n_removed_spots / len(df) if len(df) > 0 else 0.0
    print(f"\n  In tissue:  {n_kept:,} spots")
    print(f"  Removed:    {n_removed_spots:,} spots ({pct:.1f}%)")

    # ---- Save filtered rowsums ------------------------------------------
    os.makedirs(args.out_dir, exist_ok=True)
    base = os.path.basename(args.rowsums)
    stem = os.path.splitext(base)[0]
    out_file = os.path.join(args.out_dir, stem + "_density_filtered.csv")

    df_filtered = df_rs.loc[df.index[spot_in_tissue]].copy()
    df_filtered.to_csv(out_file, index=False)
    print(f"\nDone! Filtered CSV saved to {out_file}")

    # ---- Diagnostic plot ------------------------------------------------
    if args.plot:
        plot_file = os.path.join(args.out_dir, stem + "_density_plot.png")
        fig, axes = plt.subplots(1, 2, figsize=(16, 8))

        # Left: density heatmap
        ax = axes[0]
        d_plot = np.maximum(density, 1.0)
        im = ax.imshow(d_plot.T, origin="lower", aspect="equal",
                       cmap="inferno_r",
                       norm=LogNorm(vmin=1, vmax=max(density.max(), 10)),
                       extent=[x_min, x_max, y_min, y_max])
        ax.set_title("UMI density (log scale)")
        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

        # Right: tissue mask + spot overlay
        ax = axes[1]
        mask_rgb = np.zeros((nx, ny, 3))
        mask_rgb[tissue_mask] = [0.2, 0.6, 0.2]
        mask_rgb[~tissue_mask] = [0.95, 0.95, 0.95]
        ax.imshow(np.transpose(mask_rgb, (1, 0, 2)),
                  origin="lower", aspect="equal",
                  extent=[x_min, x_max, y_min, y_max])

        x_in = x_all[spot_in_tissue]
        y_in = y_all[spot_in_tissue]
        x_out = x_all[~spot_in_tissue]
        y_out = y_all[~spot_in_tissue]
        if len(x_in) > 0:
            ax.scatter(x_in, y_in, c="green", s=0.05, alpha=0.3,
                       label=f"in tissue ({n_kept:,})")
        if len(x_out) > 0:
            ax.scatter(x_out, y_out, c="red", s=0.05, alpha=0.3,
                       label=f"removed ({n_removed_spots:,})")
        ax.set_title("Tissue mask + spot classification")
        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        ax.legend(loc="upper right", fontsize=9, markerscale=10)

        fig.savefig(plot_file, dpi=200, bbox_inches="tight", pad_inches=0.2)
        plt.close(fig)
        print(f"Diagnostic plot saved to {plot_file}")


if __name__ == "__main__":
    main()
