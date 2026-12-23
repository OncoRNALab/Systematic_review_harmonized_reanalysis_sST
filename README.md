# Systematic review & harmonized re-analysis of sequencing-based spatial transcriptomics

This repository contains the used scripts for the analyses performed in the systematic review of sequencing-based spatial transcriptomics platforms.

Per platform, a custom script was created that calculates the number of UMIs and genes per spot as well as the number of UMIs per gene and in how many spots this gene was picked up. These scripts are located in the folder 'Platform_scripts'. Each time, this consists out of a .sh and .py script. The .sh script is used for job submission if required. The excel file "per_platform_input_annotation.xlsx" contains information about the input samples per platform. 

All intermediate data can be found on zenodo at 10.5281/zenodo.25488668.

- gene_summary.zip: Summary files containing the number of UMIs per gene and number of spots a gene is picked up.
- Stats_underTissue.tar.gz: Summary files containing the number of UMIs and genes per spot.

## Part 1: Calculation & data-analysis of the normalized capture performance metric.

### A. Features under tissue **surface area corrected** capture performance

**Capture_performance/surface_corrected:** Contains the R script used to generate the visualisations.

- capture_performance_surface_only.Rmd: data used to create the visualizations is present in "extended data - metric calculation"

### B. Features under tissue **surface area corrected** AND **depth corrected** capture performance

**Capture_performance/surfaceANDdepth_corrected:**

## Part 2: Calculation & data-analysis of the captured genes.

**Gene summary files:** The gene information summary files as input for the scripts will be uploaded elsewhere.

**Gene_metric/gene_correlation:** Contains the scripts used to calculate the pairwise correlations between samples and summarise per platform.

- submit_gene_metric.sh
- gene_metric_matrix.R
- heatmap_gene_metric.R
- submit_gene_metric_summary.sh
- gene_metric_matrix_summary.R

**Gene_metric/gene_content:** Contains the scripts used to calculate the pairwise Jaccard metric & Overlap coëfficient between samples and summarise per platform.

- submit_gene_content.sh
- gene_content_upset.R
- submit_gene_content_summary.sh
- gene_content_summary.R

**Gene_metric/biotypes:** Contains the scripts used to calculate the average biotype composition over tissue replicates per platform.

- submit_biotypes.sh
- biotypes.R

**Gene_metric/cumulative_contribution:** Contains the scripts used to calculate the ranked cumulative contribution of the UMIs per gene over tissue replicates per platform.

- submit_cumulative_constribution.sh
- cumulative_contribution.R

**Gene_metric/ensembl_annotion:** Contains the rds-objects and sample level annotation with the used ensembl annotations. 

- biotype_cache_mouse.rds
- enemble_gene_cache_biomart.rds
- annotation_gene_metric.xlsx
