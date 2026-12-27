# Bioinformatics & Modelling Scripts

R and Python scripts for **proteomics quality control and downstream analysis**, **genomic epidemiology (SNP distances, clustering and phylogenetic plots)** and **mathematical modelling of infectious disease transmission, including tuberculosis**.

Author: [Chacha Issarow, PhD](https://orcid.org/0000-0003-2520-4141) | [Google Scholar](https://scholar.google.com/citations?user=h5C5V9cAAAAJ&hl=en) | Cape Town, South Africa

> **Note:** No data are included in this repository. Scripts use placeholder paths (such as `path/to/file`) that you must replace with your own before running.

---

## Repository structure

```
bioinformatics-modelling-scripts/
├── proteomics/       Mass spectrometry QC and downstream analysis (R)
├── genomics/         Pairwise SNP distances, clustering and phylogenetic plots (R)
├── modelling/        Compartmental and age-structured transmission models (R, Python)
└── visualisation/    Heatmaps (R)
```

## Contents

### proteomics/

| File | What it does |
|---|---|
| `masspec_QC_pipeline.Rmd` | Quality-control pipeline for DIA and DDA mass spectrometry data. Imports the protein or peptide matrix from search engines such as DIA-NN, Spectronaut, MaxQuant, Proteome Discoverer or Skyline, then filters and normalises the data and produces QC plots: missing values, intensity distributions, data completeness, coefficients of variation, PCA, sample correlation and heatmaps. |
| `masspec_QC_and_downstream_analysis_pipeline.Rmd` | Extends the QC pipeline with downstream analysis: log2 transformation, normalisation, differential analysis with `limma`, and gene ontology and pathway enrichment with `clusterProfiler`, `enrichplot`, `DOSE` and `pathview`. |
| `QC_downstream_pipeline_updates.R` | A single R script that works with DIA-NN, Spectronaut and MaxQuant output. Includes loess and median normalisation, protein-level quantification, customisable QC thresholds with automatic flagging and recommendations, differential analysis (`limma`) and enrichment (`clusterProfiler`, `ReactomePA`). |

Main packages: `protti`, `tidyverse`, `limma`, `pheatmap`, `clusterProfiler`, `org.Hs.eg.db`, `ReactomePA`.

### genomics/

| File | What it does |
|---|---|
| `pairwise_comparison.R` | Calculates pairwise SNP distances from an aligned FASTA file (`ape`, `adegenet`), summarises them (mean, median, histogram), draws a distance heatmap and exports the distance matrix. |
| `pairwise_segsites.R` | Pairwise genetic distance and segregating-site comparisons between groups of aligned sequences. |
| `cluster_definition.R` | Groups genomes into clusters from pairwise SNP distances: builds a distance matrix from an alignment, applies hierarchical clustering (`agnes`, average linkage) and cuts the tree at a 5-SNP threshold. |
| `DR_treemod_modified.R` | Plots a rooted phylogenetic tree (`ggtree`, `ape`, `phytools`) with a heatmap of drug-resistance mutations alongside the isolates. |

### modelling/

| File | What it does |
|---|---|
| `ode_simulation.R` | Deterministic compartmental model of infectious disease transmission with susceptible, two latent, infectious and recovered classes, solved with `deSolve`. Parameters are defined at the top of the script. |
| `ode_simulation.py` | The same type of model in Python 3 (`numpy`, `pylab`) using a simple time-stepping loop. |
| `vaccine_age_model.py` | Age-structured tuberculosis transmission model with vaccination, using age-dependent parameters for nine age groups. Runs on Python 3 (`numpy`, `scipy`, `matplotlib`) in about 20 seconds and produces notification-rate and cumulative-incidence plots by age. |

### visualisation/

| File | What it does |
|---|---|
| `heatmaps2.R` | Heatmaps (`ComplexHeatmap`, `NMF`) of a sample-by-variable matrix, annotated by clinical groups such as HIV status, age group and tumour stage. |

---

## Requirements

- R (4.0 or later) with the packages listed at the top of each script. Install CRAN packages with `install.packages()` and Bioconductor packages (for example `limma`, `clusterProfiler`, `org.Hs.eg.db`) with `BiocManager::install()`.
- Python 3 with `numpy`, `scipy` and `matplotlib` (for the scripts in `modelling/`).

## How to use

1. Clone the repository: `git clone https://github.com/Issarow/bioinformatics-modelling-scripts.git`
2. Open the script you need and replace the placeholder paths (for example in `setwd()` and `read.*()` calls) with your own.
3. For the R Markdown pipelines, open the `.Rmd` file in RStudio and knit it. Alternatively, copy the code chunks into an ordinary R script and remove the chunk markers.
4. Check the parameter values at the top of each modelling script before running it.

## Citation and licence

If you use these scripts in your work, please cite the relevant publications listed on my [Google Scholar](https://scholar.google.com/citations?user=h5C5V9cAAAAJ&hl=en) profile or contact me. This repository is released under the [MIT Licence](LICENSE).

## Contact

Chacha Issarow, PhD | cissarow@gmail.com
