# scPrimeR

**scPrimeR** processes and analyses scPrime-seq data: single-cell RNA-seq of
prime-edited cells that also carry lineage-tracing barcodes. Each cell has

- a **puro-barcode**, a lineage-tracing barcode shared by all cells that 
  originated from the same ancestor cell and editing event, and
- a **pegRNA** ("peg"), the prime-editing guide that defines the perturbation.

Cells that have the same puro-barcode, also have the same pegRNA. 

scPrimeR uses the puro-barcode system to:

- **call puro-barcodes and pegRNAs robustly**, assigning a pegRNA to a cell only
  if the assignment agrees with the puro-barcode assignment;
- **test for differential expression** at gene level (NEBULA) and pathway
  level (linear mixed models), with the puro-barcode as a random effect so that
  cells from one clone are not treated as independent replicates;
- **plot the results**, with QC plots, volcano plots and pathway heatmaps.

## System requirements

**Operating system.** scPrimeR is a pure R package and runs on any operating
system supported by R and Bioconductor (macOS, Linux, Windows).

**Tested on:** macOS Sequoia 15.7.3 (Apple Macbook Pro, 18 GB RAM), R 4.4.2,
Bioconductor 3.20.

**Hardware.** No non-standard hardware is required. The demo runs on a
standard laptop.

**Software dependencies.** R (≥ 4.4) and the packages below. The versions
are those scPrimeR was tested with; the full list, including indirect
dependencies, is in the *Session information* section of the vignette.

| Source | Package (tested version) |
|---|---|
| CRAN | dplyr 1.2.1, ggplot2 4.0.3, ggrepel 0.9.8, gridExtra 2.3.1, lme4 2.0.1, lmerTest 3.2.1, Matrix 1.7.1, mixsmsn 1.1.12, nebula 1.5.8, patchwork 1.3.2, pheatmap 1.0.13, purrr 1.2.2, readr 2.2.0, scales 1.4.0, Seurat 5.4.0, sn 2.1.3, stringr 1.6.0, tibble 3.3.1 |
| Bioconductor 3.20 | SingleCellExperiment 1.28.1, SummarizedExperiment 1.36.0, scater 1.34.1, scran 1.34.0 |
| For the vignette and tests | BiocStyle 2.34.0, knitr 1.51, rmarkdown 2.30, testthat 3.3.2 |

## Installation guide

Install the Bioconductor dependencies first, then the package from GitHub:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("SingleCellExperiment", "SummarizedExperiment",
                       "scater", "scran", "BiocStyle"))

if (!requireNamespace("remotes", quietly = TRUE))
  install.packages("remotes")
remotes::install_github("StatOVarI-lab/scPrimeR", build_vignettes = TRUE,
                        dependencies = TRUE)
```

**Typical install time.** Once its dependencies are installed, scPrimeR
itself installs in about 15 seconds. Installing all dependencies into an
empty R library typically takes 10–30 minutes on a normal desktop/laptop computer.

## Demo

The package vignette simulates a small scPrime-seq dataset
(two samples, 50 lineages and about 700 cells each, six pegRNAs) and runs the
complete workflow on it: reading in the count matrices, calling puro-barcodes
and pegRNAs and gene- and pathway-level differential testing. 
Because the data are simulated, the true lineage and pegRNA of
every cell are known, so the results can be checked against the truth.

**Instructions.** To read the rendered demo:

```r
vignette("scPrimeR", package = "scPrimeR")
```

To run it yourself, render the vignette from a clone of this repository:

```r
rmarkdown::render("vignettes/scPrimeR.Rmd")
```

All demo files are written to a temporary folder.

**Demo output.**

- The simulated barcode counts are deliberately noisy. Barcode calling uses
  thresholds of about 6–9 (lower) and 11–19 (upper) UMIs, and assigns both a
  puro-barcode and a pegRNA to about a third of the cells; both calls match
  the simulated truth in about 98% of these cells.
- Gene-level differential expression (NEBULA) finds about 20–25 of the 60
  simulated differentially expressed genes at FDR < 0.1, with almost no false
  positives.
- Pathway testing recovers the simulated pathway effect in one
  pegRNA as the top hit, with an estimated effect of about 1.25
  (simulated value: 1).
- QC plots, a volcano plot and a pathway heatmap.

**Expected run time:** about 45 seconds on a normal desktop computer
(45 seconds on the test machine above).

## Instructions for use

The vignette's *Instructions for use* section explains how to run scPrimeR
on your own data, step by step. A minimal barcode-calling run on Cell Ranger
output looks like this:

```r
library(scPrimeR)
set.seed(100)  # barcode calling uses random sub-sampling and initialisation

counts <- read_in_filtered_matrix("path/to/sample", keep_mRNA = FALSE)
puro   <- counts[grepl("^puro", rownames(counts)), ]
peg    <- counts[grepl("^peg",  rownames(counts)), ]

grid <- list(list(g = 3, thresh = 1), list(g = 3, thresh = 2), list(g = 2, thresh = 1))
run_full_barcode_assignment_pipeline(
  puro_matrices = list(puro), peg_matrices = list(peg), ids = "sample1",
  param_list_puro = grid, param_list_peg = grid,
  output_dir = "results"
)
# Final assignments: results/merged_puro_peg_assignments_extended_sample1.csv
```

Adjust the `"^puro"` and `"^peg"` patterns to match the feature IDs in your
Cell Ranger reference. The `results` folder must exist before you run this.

**Check the barcode thresholds.** The thresholds come from a fitted model, which
occasionally fails, which can usually be resolved by changing the input parameters 
`thresh` or `g`. For every sample, look at the QC plots
(`barcode_QC_<sample>_puro_param<n>.pdf` and
`barcode_QC_<sample>_peg_param<n>.pdf`) and the share of assigned cells:

- **Unusually low share of assigned cells** compared with your other samples and 
  if not caused by experimental differences or problems.
- **Lower threshold above the upper one:** signal was mistaken for background,
  and most cells are left unassigned. scPrimeR gives a warning.
- **Upper threshold inside the background peak:** background counts are called
  as barcodes. There is no automated warning by scPrimeR, so check this using the plots.

In any of these cases, try a different `thresh` or `g`. See *Checking the
thresholds* in the vignette for details. 

**Reproducing the results in the paper.** The analysis scripts for the
manuscript, with step-by-step instructions, are in
<https://github.com/StatOVarI-lab/scPrime_seq_analysis_code>.


## Citation

If you use scPrimeR, please cite:

> *[TO BE ADDED]*

## License

GPL-3. See [LICENSE](LICENSE).

## AI support

Claude Opus 5.5 was used to support with documentation and testing. All AI contributions 
have been reviewed by the author. 

## Issues

Please report bugs and questions at
<https://github.com/StatOVarI-lab/scPrimeR/issues>.
