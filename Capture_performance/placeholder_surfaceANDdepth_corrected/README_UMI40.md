# UMI40: depth-matched UMI density

Code to estimate UMI40, the number of UMIs per µm² of tissue-covered features at a
reference sequencing depth of 40 raw reads per µm², as used in *A systematic review and
harmonized re-analysis of sequencing-based spatial transcriptomics platforms*
(Van Droogenbroeck, Soulliaert et al.).

Reported UMI densities depend strongly on how deeply a sample was sequenced. UMI40
removes this effect by estimating, from the duplication pattern of the raw reads, how
many UMIs would have been detected if every sample had been sequenced to the same depth
per µm² of tissue.

## Method in short

1. **Random pilot.** A random 5 % of the read pairs of each sample is taken (R1 and R2
   sampled together).
2. **Trimming** (`01_trim_reads.sh`). Reads are cut to a fixed length, so that errors in
   low-quality read ends do not hide duplicates.
3. **Clone-size histogram** (`02_clone_histogram.sh`). Clumpify groups identical and
   near-identical reads (up to 2 substitutions) in a single pass over all pilot reads and
   counts how often each unique sequence was observed.
4. **UMI40** (`03_umi_density.sh`). preseqR fits a species accumulation curve f to the
   histogram. The observed UMI count of the full dataset is rescaled to the reference
   depth and divided by the tissue-covered area:

   ```
   U(n_ref) = U_full * f(n_ref) / f(R_full)
   UMI40    = U(n_ref) / area_um2
   ```

   with `R_full` the raw read pairs of the full dataset and `n_ref = 40 x area_um2`.
   95 % confidence intervals come from 200 bootstrap replicates of the pilot histogram.

To check the estimate for a sample, run the same three steps on the full FASTQ files
instead of the 5 % pilot.

The approach assumes that UMI accumulation follows sequence-level duplication. Developers
who have access to UMI-level data can estimate UMI40 directly from UMI saturation.

## Repository content

| Script | Content |
|---|---|
| `scripts/01_trim_reads.sh` | step 1: fixed-length trimming (cutadapt) |
| `scripts/02_clone_histogram.sh` | step 2: clone-size histogram (Clumpify) |
| `scripts/03_umi_density.sh` | step 3: UMI40 with 95 % CI (preseqR) |

## Usage

The scripts are written for an HPC cluster with Slurm. Steps 1 and 2 run per sample;
step 3 runs once for all samples listed in a manifest.

```bash
mkdir -p logs

# 1. trim (lengths of read 1 and read 2; default 120 nt for both)
sbatch scripts/01_trim_reads.sh SRR28047882_random5P . PE 120

# 2. clone-size histogram of the trimmed reads
sbatch scripts/02_clone_histogram.sh SRR28047882_random5P_temptrim clumpout_SRR28047882_random5P PE

# 3. UMI40 for all samples in the manifest
sbatch scripts/03_umi_density.sh manifest.tsv results
```

### Manifest format (tab-separated, with header)

| Column | Meaning |
|---|---|
| `samplename` | sample identifier |
| `hist` | clone-size histogram of the pilot (clone size, number of clones) |
| `U_full` | UMIs in the tissue-covered features of the full count table |
| `R_full` | raw read pairs of the full dataset |
| `n_ref` | reference depth in read pairs (40 x `area_um2`) |
| `area_um2` | tissue-covered feature area in µm² |

### Output columns of `umi_density_all_results.tsv`

`pilot_pairs`, `pilot_distinct` and `pilot_dup_pct` describe the pilot; `U_n_ref` with
`U_n_ref_ci_lo` and `U_n_ref_ci_hi` is the estimated UMI count at the reference depth;
`UMIs_per_um2` with `UMIs_per_um2_lo` and `UMIs_per_um2_hi` is UMI40 with its 95 % CI;
`bootstrap_ok` and `bootstrap_fails` count the bootstrap replicates.

## Software

| Tool | Version | Reference |
|---|---|---|
| cutadapt | 4.9 | Martin, EMBnet.journal 17, 10–12 (2011) |
| BBMap / Clumpify | 39.19 | Bushnell, BBMap (sourceforge.net/projects/bbmap) |
| R | 4.6.1 | |
| preseqR | 4.0.0 | Deng et al., Quant. Biol. 3, 135–144 (2015) |

The scripts load these with `module load` as on the Flemish Supercomputer Center (VSC);
adjust the module names, or install the tools, for another system.

## Trim lengths per platform

| Platform | Read 1 (nt) | Read 2 (nt) |
|---|---|---|
| *fill in* | | |

## Citation

If you use this code, please cite the manuscript above.
