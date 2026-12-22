"""
novast_tissue_mask.py

Refines NovaST tissue-coverage spot calling by removing background/ambient
UMI-positive spots that fall outside the actual tissue footprint, using
spatial morphology alone (no UMI-count thresholding).

Rationale:
  A simple ">=1 transcript" call (see novast_tissue_coverage.py) overcalls
  tissue area, because some spots outside the tissue pick up ambient/noise
  transcripts. The true tissue-covered spots form a single dense,
  contiguous blob; noise spots are sparse and scattered outside it. This
  script exploits that spatial structure to clean up the call.

Pipeline:
  1. Load the barcode pickle -> full theoretical spot array (all_x, all_y).
  2. Stream gem.txt -> unique (x,y) with >=1 transcript ("raw covered" spots).
  3. Estimate the native spot pitch directly from the pickle coordinates.
  4. Rasterize the raw-covered spots onto a coarser binned grid (bin count
     chosen so the grid stays memory-feasible -- a full-resolution grid
     over the entire chip would be far too large to hold in RAM).
  5. Binary morphological opening (strip isolated/sparse noise) followed by
     closing (fill small dropout gaps) on the binned tissue mask.
  6. Connected-component labeling; keep only the single largest component
     (one tissue section).
  7. Map the cleaned low-res mask back onto the native-resolution matched
     spots: a matched spot is kept only if it both has >=1 transcript AND
     its bin falls inside the cleaned tissue mask.
  8. Write filtered CSV (barcode,x,y) of true-tissue spots and a PNG
     (yellow = all possible spots, red = final true-tissue spots).

Usage:
    python novast_tissue_mask.py <pickle_file> <gem_txt_file> <output_prefix> \
        [--chunksize N] [--bin-px N] [--spot-pitch-um F] \
        [--open-um F] [--close-um F] [--img-size N]

Notes on tuning --open-um / --close-um:
    These control how aggressively noise is stripped vs. how much small
    real gaps inside tissue are filled. Defaults (15 um / 30 um) are a
    reasonable starting point. Inspect the output PNG:
      - If noise still bleeds into the kept mask -> increase --open-um.
      - If thin real tissue structures / edges are being eaten away
        -> decrease --open-um (and/or --close-um).

Dependencies: numpy, pandas, scipy, matplotlib
"""

import argparse
import gc
import pickle
import numpy as np
import pandas as pd
from scipy import ndimage
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def load_gem_coords(gem_path, chunksize):
    """Stream the gem.txt file and collect unique (x, y) coordinates with data."""
    coords = set()
    total_rows = 0
    reader = pd.read_csv(
        gem_path,
        sep="\t",
        comment="#",
        chunksize=chunksize,
        usecols=["x", "y"],
        dtype={"x": "int64", "y": "int64"},
    )
    for chunk in reader:
        total_rows += len(chunk)
        coords.update(zip(chunk["x"].to_numpy().tolist(), chunk["y"].to_numpy().tolist()))
        print(f"  processed {total_rows} rows, {len(coords)} unique coords so far", flush=True)
    return coords, total_rows


def estimate_pitch(sorted_unique_vals):
    """Estimate native spot pitch (in raw coordinate units) as a low
    percentile of the nonzero gaps between consecutive unique coordinate
    values. Using a low percentile rather than the bare minimum makes this
    robust to occasional duplicate/rounding artifacts."""
    diffs = np.diff(sorted_unique_vals)
    diffs = diffs[diffs > 0]
    if len(diffs) == 0:
        return 1.0
    return float(np.percentile(diffs, 5))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("pickle_file")
    parser.add_argument("gem_txt_file")
    parser.add_argument("output_prefix")
    parser.add_argument("--chunksize", type=int, default=5_000_000)
    parser.add_argument("--bin-px", type=int, default=6000,
                         help="Resolution (px, longer axis) of the working grid used for "
                              "morphological filtering. Larger = finer detail but more RAM "
                              "(a full-native-resolution grid is not feasible at this scale).")
    parser.add_argument("--spot-pitch-um", type=float, default=0.625,
                         help="Center-to-center spot pitch in microns. Used only to convert "
                              "--open-um / --close-um into working-grid pixels; detection of "
                              "the pitch in raw coordinate units is done automatically.")
    parser.add_argument("--open-um", type=float, default=15.0,
                         help="Morphological opening size in microns "
                              "(removes isolated background noise spots). Tune based on "
                              "visual inspection of the output PNG.")
    parser.add_argument("--close-um", type=float, default=30.0,
                         help="Morphological closing size in microns "
                              "(fills small dropout gaps inside real tissue). Tune based on "
                              "visual inspection of the output PNG.")
    parser.add_argument("--img-size", type=int, default=6000,
                         help="Resolution (px, longer axis) of the output PNG.")
    parser.add_argument("--min-component-frac", type=float, default=0.02,
                         help="Keep connected components whose size is at least this "
                              "fraction of the largest component's size. Handles chips/flow "
                              "cells built from multiple tiles, where narrow physical gaps "
                              "between tiles (or fiducial markers) can split one real tissue "
                              "section into several disconnected components after "
                              "morphological filtering. Components smaller than this "
                              "threshold are treated as background noise and dropped.")
    args = parser.parse_args()

    csv_out = f"{args.output_prefix}_true_tissue_spots.csv"
    png_out = f"{args.output_prefix}_tissue_mask.png"

    print("Step 1: streaming gem file for unique (x,y) with >=1 transcript")
    print(f"  file: {args.gem_txt_file}")
    gem_coords, total_gem_rows = load_gem_coords(args.gem_txt_file, args.chunksize)
    print(f"Total gem.txt rows: {total_gem_rows}")
    print(f"Unique raw-covered (x,y): {len(gem_coords)}")

    print("\nStep 2: loading barcode pickle (full theoretical spot array)")
    print(f"  file: {args.pickle_file}")
    with open(args.pickle_file, "rb") as f:
        barcode_dict = pickle.load(f)
    n_total = len(barcode_dict)
    print(f"Total barcodes in pickle: {n_total}")

    # Single pass into preallocated arrays -- avoids holding the dict AND
    # two full-size intermediate Python lists (keys, values) in memory at
    # once, which is what was causing the OOM kill on large pickles.
    all_x = np.empty(n_total, dtype=np.int64)
    all_y = np.empty(n_total, dtype=np.int64)
    barcodes = np.empty(n_total, dtype=object)
    for i, (bc, xy) in enumerate(barcode_dict.items()):
        barcodes[i] = bc
        all_x[i] = xy[0]
        all_y[i] = xy[1]
        if (i + 1) % 50_000_000 == 0:
            print(f"  processed {i + 1}/{n_total} pickle entries", flush=True)
    del barcode_dict
    gc.collect()

    print("\nStep 3: flagging raw-covered spots (>=1 transcript) against pickle reference")
    xy_tuples = list(zip(all_x.tolist(), all_y.tolist()))
    raw_matched_mask = np.fromiter(
        (t in gem_coords for t in xy_tuples), dtype=bool, count=len(xy_tuples)
    )
    del xy_tuples
    print(f"Raw-covered spots found in pickle reference: {int(raw_matched_mask.sum())}")

    print("\nStep 4: estimating native spot pitch from pickle coordinates")
    pitch_x = estimate_pitch(np.unique(all_x))
    pitch_y = estimate_pitch(np.unique(all_y))
    print(f"Estimated pitch: x={pitch_x:.3f} raw units, y={pitch_y:.3f} raw units "
          f"(user-specified physical pitch: {args.spot_pitch_um} um center-to-center)")

    x_min, x_max = all_x.min(), all_x.max()
    y_min, y_max = all_y.min(), all_y.max()
    x_range = max(x_max - x_min, 1)
    y_range = max(y_max - y_min, 1)
    print(f"Coordinate range: x [{x_min}, {x_max}], y [{y_min}, {y_max}]")

    if x_range >= y_range:
        grid_w = args.bin_px
        grid_h = max(int(args.bin_px * y_range / x_range), 1)
    else:
        grid_h = args.bin_px
        grid_w = max(int(args.bin_px * x_range / y_range), 1)

    um_per_px_x = (x_range * args.spot_pitch_um / pitch_x) / grid_w
    um_per_px_y = (y_range * args.spot_pitch_um / pitch_y) / grid_h
    um_per_px = (um_per_px_x + um_per_px_y) / 2
    print(f"Working grid for morphological filtering: {grid_w} x {grid_h} px, "
          f"~{um_per_px:.3f} um/px")

    open_radius_px = max(int(round((args.open_um / um_per_px) / 2)), 1)
    close_radius_px = max(int(round((args.close_um / um_per_px) / 2)), 1)
    print(f"Opening: radius {open_radius_px} px (~{args.open_um} um)")
    print(f"Closing: radius {close_radius_px} px (~{args.close_um} um)")

    print("\nStep 5: rasterizing raw-covered spots onto working grid")
    bin_x = ((all_x[raw_matched_mask] - x_min) / x_range * (grid_w - 1)).astype(np.int32)
    bin_y = ((all_y[raw_matched_mask] - y_min) / y_range * (grid_h - 1)).astype(np.int32)
    grid = np.zeros((grid_h, grid_w), dtype=bool)
    grid[bin_y, bin_x] = True
    print(f"Occupied grid cells before cleanup: {int(grid.sum())}")

    print("\nStep 6: morphological opening (remove noise) + closing (fill gaps)")
    struct = ndimage.generate_binary_structure(2, 1)
    grid_opened = ndimage.binary_opening(grid, structure=struct, iterations=open_radius_px)
    grid_closed = ndimage.binary_closing(grid_opened, structure=struct, iterations=close_radius_px)
    print(f"Occupied grid cells after opening: {int(grid_opened.sum())}")
    print(f"Occupied grid cells after closing: {int(grid_closed.sum())}")

    print("\nStep 7: connected component labeling")
    labeled, n_components = ndimage.label(grid_closed)
    if n_components == 0:
        raise RuntimeError(
            "No connected components survived morphological filtering -- "
            "try smaller --open-um / --close-um values."
        )
    sizes = ndimage.sum(grid_closed, labeled, index=range(1, n_components + 1))
    largest_size = sizes.max()

    # Flow cells/chips built from multiple tiles have narrow physical gaps
    # (and fiducial markers) between tiles, which can split one real tissue
    # section into several disconnected components. Keep every component
    # that is a substantial fraction of the largest one (real tissue
    # fragments), and drop only components that are small relative to it
    # (background noise specks).
    keep_labels = np.where(sizes >= args.min_component_frac * largest_size)[0] + 1
    tissue_mask = np.isin(labeled, keep_labels)

    print(f"Found {n_components} connected component(s)")
    print(f"Largest component size: {int(largest_size)} cells")
    print(f"Kept {len(keep_labels)} component(s) with size >= "
          f"{args.min_component_frac:.2%} of largest "
          f"(total kept: {int(tissue_mask.sum())} cells, "
          f"{tissue_mask.sum() / sizes.sum():.2%} of cleaned foreground)")
    dropped = n_components - len(keep_labels)
    if dropped > 0:
        print(f"Dropped {dropped} small component(s) as noise")

    print("\nStep 8: mapping native-resolution spots back onto the cleaned tissue mask")
    bx_all = ((all_x - x_min) / x_range * (grid_w - 1)).astype(np.int32)
    by_all = ((all_y - y_min) / y_range * (grid_h - 1)).astype(np.int32)
    in_tissue_mask = tissue_mask[by_all, bx_all]
    final_mask = raw_matched_mask & in_tissue_mask
    n_final = int(final_mask.sum())
    n_raw = int(raw_matched_mask.sum())

    print("\n--- Summary ---")
    print(f"Total pickle spots (all possible):        {n_total}")
    print(f"Raw UMI-positive spots (>=1 transcript):  {n_raw}")
    print(f"Final true-tissue spots:                  {n_final}")
    print(f"Raw coverage fraction:   {n_raw / n_total:.4%}")
    print(f"True tissue coverage:    {n_final / n_total:.4%}")
    if n_raw > 0:
        print(f"Noise spots removed:     {n_raw - n_final} "
              f"({(n_raw - n_final) / n_raw:.2%} of raw-covered spots)")

    print(f"\nWriting CSV: {csv_out}")
    out_df = pd.DataFrame({
        "barcode": barcodes[final_mask],
        "x": all_x[final_mask],
        "y": all_y[final_mask],
    })
    out_df.to_csv(csv_out, index=False)
    print(f"CSV written ({n_final} rows)")

    print(f"\nStep 9: rendering PNG: {png_out}")
    img_size = args.img_size
    if x_range >= y_range:
        img_w = img_size
        img_h = max(int(img_size * y_range / x_range), 1)
    else:
        img_h = img_size
        img_w = max(int(img_size * x_range / y_range), 1)

    px_x = ((all_x - x_min) / x_range * (img_w - 1)).astype(np.int32)
    px_y = ((all_y - y_min) / y_range * (img_h - 1)).astype(np.int32)

    ALL_COLOR = np.array([255, 220, 0], dtype=np.uint8)     # yellow: all possible spots
    TISSUE_COLOR = np.array([220, 0, 0], dtype=np.uint8)    # red: final true-tissue spots

    canvas = np.full((img_h, img_w, 3), 255, dtype=np.uint8)
    canvas[img_h - 1 - px_y, px_x] = ALL_COLOR
    canvas[img_h - 1 - px_y[final_mask], px_x[final_mask]] = TISSUE_COLOR

    fig, ax = plt.subplots(figsize=(20, 20 * img_h / img_w))
    ax.imshow(canvas, extent=[x_min, x_max, y_min, y_max], origin="lower")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        f"NovaST true tissue coverage (spatially filtered): all possible spots "
        f"(yellow, n={n_total}) vs. true-tissue spots (red, n={n_final}) - "
        f"{n_final / n_total:.2%} coverage"
    )
    plt.tight_layout()
    plt.savefig(png_out, dpi=200)
    print(f"Image saved to: {png_out}")


if __name__ == "__main__":
    main()