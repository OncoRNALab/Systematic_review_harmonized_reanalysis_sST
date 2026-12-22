import numpy as np
import pandas as pd
from collections import defaultdict
import sys
import os
import glob
import re
import gzip


def open_file(filename):
    if filename.endswith(".gz"):
        return gzip.open(filename, "rt")
    return open(filename, "r")


def load_first_column(filename):
    with open_file(filename) as f:
        return [line.strip().split()[0] for line in f if line.strip()]


def load_gene_identifiers(filename):
    """Load gene identifiers. If multi-column with gene symbol in col 1, prefer symbol;
    otherwise use col 0."""
    genes = []
    with open_file(filename) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            parts = line.split('\t')
            if len(parts) == 1:
                parts = line.split()
            if len(parts) >= 2 and parts[1].strip():
                genes.append(parts[1].strip())
            else:
                genes.append(parts[0].strip())
    return genes


def find_density_filtered_file(prefix, base_dir="."):
    """Locate the *density_filtered.csv file for a given sample prefix."""
    gsm_match = re.search(r'(GSM\d+)', prefix)
    gsm_id = gsm_match.group(1) if gsm_match else prefix.split('_')[0]

    search_dirs = [
        "/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-Scope-X/filter_ficture/output",
        "/kyukon/data/gent/vo/000/gvo00027/projects/Spatial/review_ST/Seq-Scope-X/filter_ficture/output",
        os.path.join(base_dir, "filter_ficture", "output"),
        os.path.join(base_dir, "..", "filter_ficture", "output"),
        "filter_ficture/output",
        os.path.join(base_dir, "filter", "output"),
        "filter/output",
        base_dir,
        "."
    ]

    for sdir in search_dirs:
        if not os.path.exists(sdir):
            continue
        cands = [
            os.path.join(sdir, f"{prefix}_rowsums_density_filtered.csv"),
            os.path.join(sdir, f"{prefix}_stats_density_filtered.csv"),
            os.path.join(sdir, f"{prefix}_density_filtered.csv"),
            os.path.join(sdir, f"{gsm_id}_rowsums_density_filtered.csv"),
            os.path.join(sdir, f"{gsm_id}_stats_density_filtered.csv"),
            os.path.join(sdir, f"{gsm_id}_density_filtered.csv"),
        ]
        for c in cands:
            if os.path.isfile(c):
                return c
        for f in glob.glob(os.path.join(sdir, f"{prefix}*density_filtered.csv")):
            if os.path.isfile(f):
                return f
        for f in glob.glob(os.path.join(sdir, f"*{gsm_id}*density_filtered.csv")):
            if os.path.isfile(f):
                return f
    return None


def load_under_tissue_barcodes(density_filtered_path):
    """Load under-tissue barcodes from the first column of the density_filtered.csv file."""
    under_tissue = set()
    with open_file(density_filtered_path) as f:
        header = f.readline()
        if not header:
            return under_tissue
        first_val = header.strip().split(',')[0].strip()
        if first_val.lower() not in ['barcode', 'bc', 'spot']:
            under_tissue.add(first_val)
        for line in f:
            line = line.strip()
            if line:
                bc = line.split(',')[0].strip()
                if bc:
                    under_tissue.add(bc)
    return under_tissue


def save_results(prefix, spot_df, gene_df):
    """Save spot metrics and distinct gene summary to project standard paths."""
    os.makedirs("Stats_underTissue", exist_ok=True)
    os.makedirs("gene_summary_underTissue", exist_ok=True)

    out_under_tissue = f"Stats_underTissue/{prefix}_stats.csv"
    out_gene_summary = f"gene_summary_underTissue/{prefix}_gene_summary.csv"

    spot_df.to_csv(out_under_tissue, index=False)
    gene_df.to_csv(out_gene_summary, index=False)

    print("  Spot stats saved to:")
    print(f"    - {out_under_tissue}")
    print("  Gene summary saved to:")
    print(f"    - {out_gene_summary}")
    print(f"  Total distinct genes detected under tissue: {len(gene_df):,}")
    print(gene_df.head())


def process_matrix_market(prefix, input_dir, under_tissue_barcodes):
    """Process 10x-style Matrix Market format (matrix.mtx, features.tsv, barcodes.tsv)."""
    print(f"\n=== Processing Matrix Market Sample: {prefix} ===")
    
    # Locate files
    barcodes_file = None
    features_file = None
    matrix_file = None

    for sep_char in ["-", "_"]:
        bf = os.path.join(input_dir, f"{prefix}{sep_char}barcodes.tsv")
        if not os.path.exists(bf):
            bf = os.path.join(input_dir, f"{prefix}{sep_char}barcodes.tsv.gz")
        ff = os.path.join(input_dir, f"{prefix}{sep_char}features.tsv")
        if not os.path.exists(ff):
            ff = os.path.join(input_dir, f"{prefix}{sep_char}features.tsv.gz")
        mf = os.path.join(input_dir, f"{prefix}{sep_char}matrix.mtx")
        if not os.path.exists(mf):
            mf = os.path.join(input_dir, f"{prefix}{sep_char}matrix.mtx.gz")

        if os.path.exists(bf) and os.path.exists(ff) and os.path.exists(mf):
            barcodes_file, features_file, matrix_file = bf, ff, mf
            break

    if not matrix_file:
        print(f"  Error: Missing Matrix Market files for prefix: {prefix}", file=sys.stderr)
        return False

    print(f"  Loading barcodes from: {barcodes_file}")
    barcodes = load_first_column(barcodes_file)
    genes = load_gene_identifiers(features_file)
    n_barcodes = len(barcodes)
    n_genes = len(genes)
    print(f"  {n_barcodes:,} barcodes, {n_genes:,} genes")

    # Tissue filtering lookup
    if under_tissue_barcodes is not None:
        is_tissue_bc = np.fromiter((bc in under_tissue_barcodes for bc in barcodes), dtype=bool, count=n_barcodes)
        n_tissue = is_tissue_bc.sum()
        print(f"  Tissue filtering: {n_tissue:,} / {n_barcodes:,} barcodes are under tissue.")
    else:
        print("  Notice: No tissue filtering applied. Treating all barcodes as under tissue.")
        is_tissue_bc = np.ones(n_barcodes, dtype=bool)

    total = np.zeros(n_barcodes, dtype=np.int64)
    gene_seen = defaultdict(set)
    gene_totals = np.zeros(n_genes, dtype=np.int64)
    gene_n_spots = np.zeros(n_genes, dtype=np.int32)

    print(f"  Streaming matrix: {matrix_file} ...")
    with open_file(matrix_file) as f:
        for line in f:
            if not line.startswith("%"):
                break  # header line skipped
        for line in f:
            parts = line.split()
            if len(parts) < 3:
                continue
            gi = int(parts[0]) - 1  # 0-based gene index
            bi = int(parts[1]) - 1  # 0-based barcode index
            v = int(parts[3]) if len(parts) >= 4 else int(parts[2])

            if v <= 0 or bi >= n_barcodes or gi >= n_genes:
                continue
            if not is_tissue_bc[bi]:
                continue

            total[bi] += v
            if gi not in gene_seen[bi]:
                gene_seen[bi].add(gi)
                gene_n_spots[gi] += 1
            gene_totals[gi] += v

    mask = total > 0
    spot_indices = np.where(mask)[0]
    spot_df = pd.DataFrame({
        "barcode": np.array(barcodes)[mask],
        "total": total[mask],
        "n": np.array([len(gene_seen[bi]) for bi in spot_indices], dtype=np.int32)
    })

    g_mask = gene_totals > 0
    gene_df = pd.DataFrame({
        "gene": np.array(genes)[g_mask],
        "times_detected": gene_totals[g_mask],
        "n_spots": gene_n_spots[g_mask]
    })

    save_results(prefix, spot_df, gene_df)
    return True


def process_transcripts_tsv(tsv_file, input_dir, under_tissue_barcodes):
    """Process Transcripts TSV format (X, Y, gene, [gene_id], gn)."""
    base_name = os.path.basename(tsv_file)
    prefix = base_name.replace(".sorted.tsv.gz", "").replace(".sorted.tsv", "").replace(".tsv.gz", "").replace(".tsv", "")
    print(f"\n=== Processing Transcripts TSV Sample: {prefix} ({base_name}) ===")

    # Inspect header
    with open_file(tsv_file) as f:
        header_line = f.readline().rstrip('\r\n')
    header_cols = [c.strip() for c in header_line.split('\t')]

    # Determine count column dynamically
    if 'gn' in header_cols:
        count_col = 'gn'
    elif 'count' in header_cols:
        count_col = 'count'
    elif len(header_cols) >= 5:
        count_col = header_cols[4]  # 5th column (Samples 91/92/93/96/97)
    elif len(header_cols) == 4:
        count_col = header_cols[3]  # 4th column (Samples 94/95)
    else:
        count_col = header_cols[-1]

    usecols = ['X', 'Y', 'gene', count_col]
    print(f"  Columns: X, Y, gene, count='{count_col}'")

    spot_totals = defaultdict(int)
    spot_genes = defaultdict(set)
    gene_totals = defaultdict(int)
    gene_spots = defaultdict(set)

    chunk_size = 2_000_000
    n_processed = 0

    print("  Streaming transcript TSV in chunks ...")
    for chunk in pd.read_csv(tsv_file, sep='\t', usecols=usecols, chunksize=chunk_size):
        chunk['barcode'] = chunk['X'].astype(str) + "x" + chunk['Y'].astype(str)

        # Apply tissue filtering
        if under_tissue_barcodes is not None:
            chunk = chunk[chunk['barcode'].isin(under_tissue_barcodes)]

        chunk = chunk[chunk[count_col] > 0]
        if len(chunk) == 0:
            continue

        # Spot totals
        for bc, val in chunk.groupby('barcode')[count_col].sum().items():
            spot_totals[bc] += val

        # Gene totals
        for g, val in chunk.groupby('gene')[count_col].sum().items():
            gene_totals[g] += val

        # Distinct pairs
        pairs = chunk[['barcode', 'gene']].drop_duplicates()
        for bc, g in zip(pairs['barcode'].values, pairs['gene'].values):
            spot_genes[bc].add(g)
            gene_spots[g].add(bc)

        n_processed += len(chunk)

    print(f"  Processed {n_processed:,} positive transcripts under tissue.")

    # Spot stats dataframe
    bcs = list(spot_totals.keys())
    spot_df = pd.DataFrame({
        "barcode": bcs,
        "total": [spot_totals[bc] for bc in bcs],
        "n": [len(spot_genes[bc]) for bc in bcs]
    })

    # Gene summary dataframe
    genes = list(gene_totals.keys())
    gene_df = pd.DataFrame({
        "gene": genes,
        "times_detected": [gene_totals[g] for g in genes],
        "n_spots": [len(gene_spots[g]) for g in genes]
    })
    gene_df = gene_df[gene_df['times_detected'] > 0]

    save_results(prefix, spot_df, gene_df)
    return True


def process_sample_target(target, base_dir="."):
    """Detect whether target is Matrix Market or Transcripts TSV and execute processing."""
    # Check if target is a file or prefix
    if os.path.isfile(target):
        file_path = target
        dir_name = os.path.dirname(file_path) or base_dir
        base_name = os.path.basename(file_path)

        if base_name.endswith("-matrix.mtx") or base_name.endswith("_matrix.mtx") or \
           base_name.endswith("-matrix.mtx.gz") or base_name.endswith("_matrix.mtx.gz"):
            prefix = base_name.replace("-matrix.mtx.gz", "").replace("_matrix.mtx.gz", "").replace("-matrix.mtx", "").replace("_matrix.mtx", "")
            density_file = find_density_filtered_file(prefix, dir_name)
            under_tissue_bcs = load_under_tissue_barcodes(density_file) if density_file else None
            return process_matrix_market(prefix, dir_name, under_tissue_bcs)

        elif base_name.endswith(".tsv") or base_name.endswith(".tsv.gz"):
            if any(k in base_name for k in ["-features", "_features", "-barcodes", "_barcodes"]):
                prefix = base_name.split("-features")[0].split("_features")[0].split("-barcodes")[0].split("_barcodes")[0]
                density_file = find_density_filtered_file(prefix, dir_name)
                under_tissue_bcs = load_under_tissue_barcodes(density_file) if density_file else None
                return process_matrix_market(prefix, dir_name, under_tissue_bcs)
            else:
                prefix = base_name.replace(".sorted.tsv.gz", "").replace(".sorted.tsv", "").replace(".tsv.gz", "").replace(".tsv", "")
                density_file = find_density_filtered_file(prefix, dir_name)
                under_tissue_bcs = load_under_tissue_barcodes(density_file) if density_file else None
                return process_transcripts_tsv(file_path, dir_name, under_tissue_bcs)

    # If target is a prefix name
    prefix = target.rstrip("/\\")
    dir_name = base_dir

    # Check for Matrix Market
    has_matrix = False
    for sep_char in ["-", "_"]:
        mf = os.path.join(dir_name, f"{prefix}{sep_char}matrix.mtx")
        mfgz = os.path.join(dir_name, f"{prefix}{sep_char}matrix.mtx.gz")
        if os.path.exists(mf) or os.path.exists(mfgz):
            has_matrix = True
            break

    if has_matrix:
        density_file = find_density_filtered_file(prefix, dir_name)
        under_tissue_bcs = load_under_tissue_barcodes(density_file) if density_file else None
        return process_matrix_market(prefix, dir_name, under_tissue_bcs)

    # Check for TSV transcripts
    tsv_cands = [
        os.path.join(dir_name, f"{prefix}.tsv"),
        os.path.join(dir_name, f"{prefix}.tsv.gz"),
        os.path.join(dir_name, f"{prefix}-transcripts.sorted.tsv"),
        os.path.join(dir_name, f"{prefix}-transcripts.sorted.tsv.gz"),
        os.path.join(dir_name, f"{prefix}.sorted.tsv"),
        os.path.join(dir_name, f"{prefix}.sorted.tsv.gz"),
    ]
    for tc in tsv_cands:
        if os.path.exists(tc):
            density_file = find_density_filtered_file(prefix, dir_name)
            under_tissue_bcs = load_under_tissue_barcodes(density_file) if density_file else None
            return process_transcripts_tsv(tc, dir_name, under_tissue_bcs)

    print(f"Error: Could not find Matrix Market or Transcript TSV files for: {target}", file=sys.stderr)
    return False


def discover_all_samples(base_dir="."):
    """Discover all Matrix Market and Transcripts TSV samples in the directory."""
    targets = []
    seen = set()

    # 1. Discover Matrix Market samples
    for mf in sorted(glob.glob(os.path.join(base_dir, "*-matrix.mtx*")) + glob.glob(os.path.join(base_dir, "*_matrix.mtx*"))):
        base = os.path.basename(mf)
        prefix = base.replace("-matrix.mtx.gz", "").replace("_matrix.mtx.gz", "").replace("-matrix.mtx", "").replace("_matrix.mtx", "")
        if prefix not in seen:
            seen.add(prefix)
            targets.append(mf)

    # 2. Discover Transcripts TSV samples
    for tf in sorted(glob.glob(os.path.join(base_dir, "*.tsv")) + glob.glob(os.path.join(base_dir, "*.tsv.gz"))):
        base = os.path.basename(tf)
        if any(k in base for k in ["-features", "_features", "-barcodes", "_barcodes"]):
            continue
        prefix = base.replace(".sorted.tsv.gz", "").replace(".sorted.tsv", "").replace(".tsv.gz", "").replace(".tsv", "")
        if prefix not in seen:
            seen.add(prefix)
            targets.append(tf)

    return targets


def main():
    if len(sys.argv) < 2 or sys.argv[1] == ".":
        print("Discovering all samples in current directory ...")
        targets = discover_all_samples(".")
        if not targets:
            print("No samples found in current directory.", file=sys.stderr)
            sys.exit(1)
    else:
        targets = sys.argv[1:]

    print(f"Found {len(targets)} sample target(s) to process.")
    success_count = 0
    for target in targets:
        try:
            if process_sample_target(target, "."):
                success_count += 1
        except Exception as e:
            print(f"Error processing target '{target}': {e}", file=sys.stderr)

    print(f"\nAll completed: {success_count}/{len(targets)} samples succeeded.")


if __name__ == '__main__':
    main()

