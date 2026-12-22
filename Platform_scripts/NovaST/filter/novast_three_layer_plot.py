
"""
novast_three_layer_plot.py

Renders a three-layer NovaST spot visualization:
  - yellow = all possible spots (from the barcode pickle)
  - red    = raw UMI-positive spots (>=1 transcript in gem.txt), i.e. the
             coverage call BEFORE spatial noise filtering
  - blue   = final true-tissue spots (from true_tissue_spots.csv, the
             output of novast_tissue_mask.py), plotted on top

Layers are painted in that order (yellow, then red, then blue) so each
subsequent layer overdraws the previous one where they overlap -- this
lets you visually confirm that the blue (final) spots are a clean subset
sitting inside the red (raw) blob, and that noise/background red pixels
outside the tissue got correctly excluded from blue.

Usage:
    python novast_three_layer_plot.py <pickle_file> <gem_txt_file> \
        <true_tissue_csv> <output_prefix> [--chunksize N] [--img-size N]

Output:
    <output_prefix>_three_layer_coverage.png
"""

import argparse
import gc
import pickle
import numpy as np
import pandas as pd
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


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("pickle_file")
    parser.add_argument("gem_txt_file")
    parser.add_argument("true_tissue_csv",
                         help="true_tissue_spots.csv produced by novast_tissue_mask.py")
    parser.add_argument("output_prefix")
    parser.add_argument("--chunksize", type=int, default=5_000_000)
    parser.add_argument("--img-size", type=int, default=6000,
                         help="Resolution (px, longer axis) of the output image")
    args = parser.parse_args()

    png_out = f"{args.output_prefix}_three_layer_coverage.png"

    print("Step 1: streaming gem file for unique (x,y) with >=1 transcript (raw coverage)")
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

    all_x = np.empty(n_total, dtype=np.int64)
    all_y = np.empty(n_total, dtype=np.int64)
    for i, (bc, xy) in enumerate(barcode_dict.items()):
        all_x[i] = xy[0]
        all_y[i] = xy[1]
        if (i + 1) % 50_000_000 == 0:
            print(f"  processed {i + 1}/{n_total} pickle entries", flush=True)
    del barcode_dict
    gc.collect()

    print("\nStep 3: flagging raw-covered spots (>=1 transcript) against pickle reference")
    xy_tuples = list(zip(all_x.tolist(), all_y.tolist()))
    raw_mask = np.fromiter(
        (t in gem_coords for t in xy_tuples), dtype=bool, count=len(xy_tuples)
    )
    del xy_tuples, gem_coords
    gc.collect()
    print(f"Raw-covered spots: {int(raw_mask.sum())}")

    print("\nStep 4: loading final true-tissue spots CSV")
    print(f"  file: {args.true_tissue_csv}")
    final_df = pd.read_csv(args.true_tissue_csv, usecols=["x", "y"], dtype={"x": "int64", "y": "int64"})
    final_coords = set(zip(final_df["x"].to_numpy().tolist(), final_df["y"].to_numpy().tolist()))
    print(f"Final true-tissue spots in CSV: {len(final_coords)}")

    print("\nStep 5: flagging final spots against pickle reference")
    xy_tuples = list(zip(all_x.tolist(), all_y.tolist()))
    final_mask = np.fromiter(
        (t in final_coords for t in xy_tuples), dtype=bool, count=len(xy_tuples)
    )
    del xy_tuples, final_coords
    gc.collect()
    print(f"Final spots matched in pickle reference: {int(final_mask.sum())}")

    print("\n--- Summary ---")
    print(f"All possible spots (yellow):        {n_total}")
    print(f"Raw UMI-positive spots (red):        {int(raw_mask.sum())}")
    print(f"Final true-tissue spots (blue):      {int(final_mask.sum())}")

    print(f"\nStep 6: rendering three-layer PNG: {png_out}")
    x_min, x_max = all_x.min(), all_x.max()
    y_min, y_max = all_y.min(), all_y.max()
    x_range = max(x_max - x_min, 1)
    y_range = max(y_max - y_min, 1)

    img_size = args.img_size
    if x_range >= y_range:
        img_w = img_size
        img_h = max(int(img_size * y_range / x_range), 1)
    else:
        img_h = img_size
        img_w = max(int(img_size * x_range / y_range), 1)
    print(f"Output image resolution: {img_w} x {img_h} pixels")

    px_x = ((all_x - x_min) / x_range * (img_w - 1)).astype(np.int32)
    px_y = ((all_y - y_min) / y_range * (img_h - 1)).astype(np.int32)

    ALL_COLOR = np.array([255, 220, 0], dtype=np.uint8)     # yellow
    RAW_COLOR = np.array([220, 0, 0], dtype=np.uint8)       # red
    FINAL_COLOR = np.array([0, 90, 220], dtype=np.uint8)    # blue

    canvas = np.full((img_h, img_w, 3), 255, dtype=np.uint8)

    # Paint in order: yellow (all) -> red (raw covered) -> blue (final), each
    # layer drawn on top of the previous one.
    canvas[img_h - 1 - px_y, px_x] = ALL_COLOR
    canvas[img_h - 1 - px_y[raw_mask], px_x[raw_mask]] = RAW_COLOR
    canvas[img_h - 1 - px_y[final_mask], px_x[final_mask]] = FINAL_COLOR

    fig, ax = plt.subplots(figsize=(20, 20 * img_h / img_w))
    ax.imshow(canvas, extent=[x_min, x_max, y_min, y_max], origin="lower")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        f"NovaST coverage: all spots (yellow, n={n_total}) | "
        f"raw UMI-positive (red, n={int(raw_mask.sum())}) | "
        f"final true-tissue (blue, n={int(final_mask.sum())})"
    )
    plt.tight_layout()
    plt.savefig(png_out, dpi=200)
    print(f"Image saved to: {png_out}")


if __name__ == "__main__":
    main()