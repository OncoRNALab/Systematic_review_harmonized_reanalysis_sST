"""
novast_tissue_coverage.py

For NovaST (STOmics/BGI GEM format) data:
  - The barcode pickle (barcode -> (x, y)) gives the full set of possible
    spot coordinates on the chip (the denominator).
  - The .gem.txt file lists transcripts by (x, y) directly; the set of
    unique (x, y) pairs appearing there are the tissue-covered spots
    (i.e. spots that captured at least one transcript).

Given the scale (~200 million coordinates), this script:
  1. Streams the gem.txt file (chunked) to collect the set of unique (x, y)
     coordinates with >=1 transcript.
  2. Loads the barcode pickle and extracts all (x, y) coordinates into numpy
     arrays (the full theoretical spot array).
  3. Computes the intersection (tissue-covered spots with data), reports
     coverage fraction, and writes a CSV of matched (barcode, x, y).
  4. Rasterizes both the full coordinate set and the matched set directly
     onto a pixel image (blue = all possible spots, red = tissue-covered
     spots with data plotted on top) and saves it as a PNG. This uses fast
     vectorized numpy indexing rather than matplotlib scatter, since a raw
     scatter of ~200 million points is not feasible to render.

Usage:
    python novast_tissue_coverage.py <pickle_file> <gem_txt_file> <output_prefix> [--chunksize N] [--img-size N]

Outputs (using <output_prefix>):
    <output_prefix>_tissue_covered_spots.csv
    <output_prefix>_coverage_spots.png
"""

import sys
import argparse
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
        coords.update(zip(chunk["x"], chunk["y"]))
        print(f"  processed {total_rows} rows, {len(coords)} unique coords so far", flush=True)

    return coords, total_rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("pickle_file")
    parser.add_argument("gem_txt_file")
    parser.add_argument("output_prefix")
    parser.add_argument("--chunksize", type=int, default=5_000_000)
    parser.add_argument("--img-size", type=int, default=6000,
                         help="Resolution (pixels) of the longer axis of the output image")
    parser.add_argument("--dot-radius", type=int, default=0,
                         help="Pixel radius painted around each spot (0 = single pixel, minimal footprint)")
    args = parser.parse_args()

    csv_out = f"{args.output_prefix}_tissue_covered_spots.csv"
    png_out = f"{args.output_prefix}_coverage_spots.png"

    print("Step 1: streaming gem file to collect unique (x,y) with transcript data")
    print(f"  file: {args.gem_txt_file}")
    gem_coords, total_gem_rows = load_gem_coords(args.gem_txt_file, args.chunksize)
    print(f"Total gem.txt rows: {total_gem_rows}")
    print(f"Unique (x,y) coordinates with >=1 transcript: {len(gem_coords)}")

    print("\nStep 2: loading barcode pickle (full theoretical spot array)")
    print(f"  file: {args.pickle_file}")
    with open(args.pickle_file, "rb") as f:
        barcode_dict = pickle.load(f)
    n_total = len(barcode_dict)
    print(f"Total barcodes in pickle: {n_total}")

    print("\nStep 3: extracting coordinates into numpy arrays and computing overlap")
    all_x = np.empty(n_total, dtype=np.int64)
    all_y = np.empty(n_total, dtype=np.int64)
    matched_mask = np.zeros(n_total, dtype=bool)

    with open(csv_out, "w") as out:
        out.write("barcode,x,y\n")
        for i, (barcode, xy) in enumerate(barcode_dict.items()):
            all_x[i] = xy[0]
            all_y[i] = xy[1]
            if xy in gem_coords:
                matched_mask[i] = True
                out.write(f"{barcode},{xy[0]},{xy[1]}\n")
            if (i + 1) % 20_000_000 == 0:
                print(f"  scanned {i + 1}/{n_total} pickle entries, "
                      f"{matched_mask.sum()} matched so far", flush=True)

    matched = int(matched_mask.sum())
    print(f"\n--- Summary ---")
    print(f"Total barcode/coordinate entries in pickle: {n_total}")
    print(f"Unique tissue-covered coordinates (gem.txt): {len(gem_coords)}")
    print(f"Matched (tissue-covered spots found in pickle reference): {matched}")
    print(f"Coverage fraction (matched / total pickle entries): {matched / n_total:.4%}")
    print(f"CSV written to: {csv_out}")

    print("\nStep 4: rasterizing individual spots (blue=all possible, red=tissue-covered)")
    x_min, x_max = all_x.min(), all_x.max()
    y_min, y_max = all_y.min(), all_y.max()
    print(f"Coordinate range: x [{x_min}, {x_max}], y [{y_min}, {y_max}]")

    img_size = args.img_size
    x_range = max(x_max - x_min, 1)
    y_range = max(y_max - y_min, 1)

    # Preserve aspect ratio: longer axis gets img_size pixels, shorter axis scaled proportionally
    if x_range >= y_range:
        img_w = img_size
        img_h = max(int(img_size * y_range / x_range), 1)
    else:
        img_h = img_size
        img_w = max(int(img_size * x_range / y_range), 1)

    print(f"Output image resolution: {img_w} x {img_h} pixels")

    # Map coordinates to pixel indices
    px_x = ((all_x - x_min) / x_range * (img_w - 1)).astype(np.int32)
    px_y = ((all_y - y_min) / y_range * (img_h - 1)).astype(np.int32)

    # Yellow background/all-possible-spots color, red for tissue-covered (better contrast
    # than blue/red, especially on typical monitor/printed output)
    ALL_COLOR = np.array([255, 220, 0], dtype=np.uint8)     # yellow
    TISSUE_COLOR = np.array([220, 0, 0], dtype=np.uint8)    # red

    # White background, RGB
    canvas = np.full((img_h, img_w, 3), 255, dtype=np.uint8)

    def paint(mask_x, mask_y, color, radius):
        """Paint a small square of `radius` pixels around each (x,y) for visibility."""
        if radius <= 0:
            canvas[img_h - 1 - mask_y, mask_x] = color
            return
        for dy in range(-radius, radius + 1):
            for dx in range(-radius, radius + 1):
                yy = np.clip(mask_y + dy, 0, img_h - 1)
                xx = np.clip(mask_x + dx, 0, img_w - 1)
                canvas[img_h - 1 - yy, xx] = color

    # All possible spots (yellow), plotted first
    paint(px_x, px_y, ALL_COLOR, args.dot_radius)

    # Tissue-covered spots with UMI data (red), plotted on top
    paint(px_x[matched_mask], px_y[matched_mask], TISSUE_COLOR, args.dot_radius)

    fig, ax = plt.subplots(figsize=(20, 20 * img_h / img_w))
    ax.imshow(canvas, extent=[x_min, x_max, y_min, y_max], origin="lower")
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    ax.set_title(
        f"NovaST tissue coverage: all possible spots (yellow, n={n_total}) vs. "
        f"tissue-covered with UMI data (red, n={matched}) - "
        f"{matched/n_total:.2%} coverage"
    )
    plt.tight_layout()
    plt.savefig(png_out, dpi=200)
    print(f"Image saved to: {png_out}")


if __name__ == "__main__":
    main()