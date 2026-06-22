> **BC205: Algorithms In Bioinformatics** | Semester Project

# Investigating the Link Between Gene Architecture and Transcriptional Mean and Noise Regulation

## Background & Context
This project builds upon the foundational methodology described by García-Blay et al. (2025) in *"Multimodal screen identifies noise-regulatory proteins"* (*Developmental Cell*). 

The goal of the project is to classify genes based on how their mean expression and transcriptional noise (overdispersion) behave under specific perturbations, and subsequently analyze how these functional categories relate to structural genomic features.

## Data Preprocessing & Gene Classification (scRNA-seq)
The initial phase of this project involved reproducing the analysis of single-cell RNA sequencing (scRNA-seq) data from two distinct experimental setups in mouse embryonic stem cells (mESCs):
1. **Cycloheximide treatment (CHX):** Global translation inhibition (3h and 6h timepoints) to identify short-acting noise regulation.
2. **Son knockdown (sonKD):** Depletion of the SON protein (24h), a top-ranked nuclear speckle-associated noise regulator.

Raw count matrices were processed and analyzed using the **BASiCS** (Bayesian Analysis of Single-Cell Sequencing data) R package. The implemented pipeline included:
* **Quality Control (QC):** Cells were strictly filtered to retain only those with total RNA counts > 4,000 and < 5% mitochondrial RNA.
* **Bayesian Modeling:** Markov Chain Monte Carlo (MCMC) simulations were executed (in regression mode, lacking spike-ins) to estimate gene-specific parameters representing technical noise, mean expression, and biological overdispersion.
* **Differential Testing:** `BASiCS_TestDE` was utilized to pinpoint significant differences in mean expression and dispersion across control and treatment conditions (Prob >= 0.75, log2 FC threshold = 1.33).

Based on these results, the transcriptome was successfully classified into distinct regulatory categories, generating the target gene lists:
* `noise_enhanced` / `noise_repressed` (Stable mean expression, significant change in overdispersion)
* `mean_enhanced` / `mean_repressed` / `unchanged` (Significant change or stability in mean expression)

## Gene Annotation & Exploratory Data Analysis
Using the categorized gene lists, **`gene_annotation.R`** merges the noise-regulated genes with comprehensive genomic features (hg38). It generates exploratory visualizations comparing CHX and sonKD conditions:
* Gene Length Distribution
* Transcript Counts per category
* Chromosomal distribution of regulated genes
* Extraction of common noise-enhanced/repressed genes between the two datasets

## Downstream Feature Analysis
The final statistical pipeline (`df_statistical_analysis.R` and `statistical_analysis.R`) rigorously tests whether structural and compositional genomic features are intrinsically linked to a gene's noise/mean regulation.

**Features Evaluated:** `Transcript Counts`, `Gene GC Content` (`gc_content_gene`), `Exon Events` (`EXS_events`), `Intron Events` (`INTR_events`), `Intron GC Content` (`gc_content_intron`).

**Statistical Levels:**
1. **Global Test:** A Kruskal-Wallis non-parametric test is applied across all 5 gene categories to determine overall significance.
2. **Pairwise Comparisons:** Post-hoc Pairwise Mann-Whitney U tests are performed with Benjamini-Hochberg (FDR) correction.
3. **One-vs-Rest:** Each specific category (e.g., `noise_enhanced`) is compared against the pool of all other genes (Rest) using a Wilcoxon Rank-Sum test, followed by FDR correction.

## Project Structure

~~~text
├── data/                                 
│   ├── raw_counts/                       # Raw scRNA-seq counts (.csv.gz)
│   ├── MCMC_objects/                     # BASiCS MCMC output (.rds)
│   ├── final_annotated_dataset.tsv       # Merged TSV of genes and features
│   ├── gene_lists/                       # Extracted lists of classified genes (.txt)
│   └── SupplementaryFile2_Gene_features_Complete_Table_hg38_240725.tsv
├── scripts/
│   ├── BASiCS_MCMC_chx.R                 # BASiCS MCMC for CHX experiment
│   ├── BASiCS_MCMC_sonkd.R               # BASiCS MCMC for sonKD experiment
│   ├── BASiCS_DE_chx.R                   # Diff. Expression & filtering for CHX
│   ├── BASiCS_DE_sonkd.R                 # Diff. Expression & filtering for sonKD
│   ├── gene_annotation.R                 # Annotation and exploratory plots
│   ├── df_statistical_analysis.R         # Prepares the final dataframe for statistical input
│   └── statistical_analysis.R            # Executes the 3-level statistical testing and plotting
├── results/
│   ├── Figure_1_All_Genes_Panel.png
│   ├── Figure_2_Common_Genes_Panel.png
│   └── statistical_results.txt
├── results_annotation/                   # Outputs from gene_annotation.R
│   ├── combined_experiments_facets.png   # Faceted exploratory plots across categories
│   ├── common_genes_facets.png           # Faceted plots directly comparing common genes
│   ├── common_noise_enhanced_genes.tsv   # Extracted common noise-enhanced genes
│   └── common_noise_repressed_genes.tsv  # Extracted common noise-repressed genes
└── README.md
~~~

## Prerequisites

To run the full pipeline, you need **R** installed along with the following packages:

~~~R
# Core processing, data manipulation & plotting
install.packages(c("data.table", "dplyr", "ggplot2", "ggpubr"))

# Single-cell analysis (Bioconductor)
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("BASiCS")
~~~

## Usage

Clone this repository, ensure your data paths point to your local server directories, and execute the scripts sequentially via terminal:

~~~bash
# 1. Generate MCMC objects (Bayesian Modeling)
Rscript scripts/BASiCS_MCMC_chx.R
Rscript scripts/BASiCS_MCMC_sonkd.R

# 2. Perform Differential Expression & Classify Genes
Rscript scripts/BASiCS_DE_chx.R
Rscript scripts/BASiCS_DE_sonkd.R

# 3. Annotate genes and generate exploratory plots
Rscript scripts/gene_annotation.R

# 4. Construct and prepare the final dataframe for statistical input
Rscript scripts/df_statistical_analysis.R

# 5. Run full 3-level statistical feature analysis & generate output panels
Rscript scripts/statistical_analysis.R
~~~

## Reference

* García-Blay, Ó., Hu, X., Wassermann, C. L., van Bokhoven, T., Struijs, F. M. B., & Hansen, M. M. K. (2025). Multimodal screen identifies noise-regulatory proteins. *Developmental Cell*, 60(1), 133-151.

## Author

* **Despoina Georgiadou** - *Bioinformatics MSc Project*
