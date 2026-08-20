# RNA-seq-Differential-Expression-Project2
# RNA-seq Differential Expression Analysis

A reproducible R workflow for count-level RNA-seq differential expression, visualization, and functional enrichment analysis.

## Overview

This repository demonstrates a complete count-level RNA-seq analysis workflow in R using a simulated human tumor-versus-normal dataset.

The project was developed as part of a bioinformatics portfolio and provides a transparent workflow that students and researchers can inspect, reproduce, adapt, and extend.

> Important: The dataset used in this project is simulated for educational and workflow-development purposes. It is not patient-derived clinical RNA-seq data, and the biological findings should not be interpreted as clinical evidence.

## Objectives

This project demonstrates how to:

* Generate a realistic negative-binomial RNA-seq count matrix
* Organize sample metadata for a two-group study design
* Filter low-count genes
* Perform variance-stabilizing transformation
* Assess samples using PCA and distance-based visualization
* Perform differential-expression analysis with DESeq2
* Identify significantly upregulated and downregulated genes
* Generate volcano plots and expression heatmaps
* Perform Gene Ontology enrichment analysis
* Perform KEGG pathway enrichment analysis
* Export result tables and figures for downstream interpretation

## Study Design

| Feature                      | Description                    |
| ---------------------------- | ------------------------------ |
| Samples                      | 20                             |
| Groups                       | 10 tumor and 10 normal         |
| Genes                        | 2,000                          |
| Count model                  | Negative binomial              |
| Differential-expression tool | DESeq2                         |
| Adjusted p-value threshold   | < 0.05                         |
| Fold-change threshold        | |log2FC| > 1                   |
| Functional analysis          | GO Biological Process and KEGG |

The simulation includes selected cancer-associated genes with predefined expression shifts, housekeeping genes with relatively stable expression, and background genes with biological variation.

## Analysis Workflow

```text
Simulated RNA-seq count matrix
        |
        v
Sample metadata
        |
        v
Low-count filtering
        |
        v
Variance-stabilizing transformation
        |
        v
Quality control and PCA
        |
        v
DESeq2 differential-expression analysis
        |
        v
Significant DEG identification
        |
        +----------------------+
        |                      |
        v                      v
Visualization           Functional enrichment
PCA                     GO Biological Process
Volcano plot            KEGG pathways
Heatmap
        |                      |
        +----------+-----------+
                   |
                   v
         Exported tables and figures
```

## Key Results

Using the current simulated dataset and analysis settings, the workflow produced:

* 20 significant differentially expressed genes
* 10 upregulated genes in the tumor group
* 10 downregulated genes in the tumor group
* 867 enriched GO terms
* 107 enriched KEGG pathways

These results describe the included simulated dataset and are intended to demonstrate the expected behavior of the workflow.

## Example Visualizations

### Principal Component Analysis

![PCA plot](Project2_RNAseq/plots/plot1_PCA.png)

### Volcano Plot

![Volcano plot](Project2_RNAseq/plots/plot3_volcano.png)

### Differentially Expressed Gene Heatmap

![DEG heatmap](Project2_RNAseq/plots/plot4_heatmap_degs.png)

### GO Enrichment

![GO enrichment](Project2_RNAseq/plots/plot5_GO_enrichment.png)

### KEGG Pathway Enrichment

![KEGG pathways](Project2_RNAseq/plots/plot6_KEGG_pathways.png)

## Repository Structure

```text
RNA-seq-Differential-Expression-Project2/
|
|-- README.md
|-- Project2_Report.docx
|
`-- Project2_RNAseq/
    |-- Project2_RNAseq_Analysis.R
    |-- Project2_all_DEG_results.csv
    |-- Project2_significant_DEGs.csv
    |-- Project2_upregulated_genes.csv
    |-- Project2_downregulated_genes.csv
    |-- Project2_GO_enrichment.csv
    |-- Project2_KEGG_pathways.csv
    |-- README.md
    `-- plots/
        |-- plot1_PCA.png
        |-- plot2_sample_distance.png
        |-- plot3_volcano.png
        |-- plot4_heatmap_degs.png
        |-- plot5_GO_enrichment.png
        `-- plot6_KEGG_pathways.png
```

## Software and Packages

The workflow was developed using R 4.5.2.

Major packages include:

* DESeq2
* clusterProfiler
* org.Hs.eg.db
* tidyverse
* ggplot2
* pheatmap
* RColorBrewer
* officer
* flextable

## Installation

Install Bioconductor packages:

```r
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

BiocManager::install(c(
  "DESeq2",
  "clusterProfiler",
  "org.Hs.eg.db"
))
```

Install CRAN packages:

```r
install.packages(c(
  "tidyverse",
  "pheatmap",
  "RColorBrewer",
  "officer",
  "flextable"
))
```

## Running the Workflow

1. Clone or download the repository.
2. Open `Project2_RNAseq/Project2_RNAseq_Analysis.R` in RStudio.
3. Install the required packages.
4. Change the `project_folder2` path to your local project directory.
5. Run the script from top to bottom.
6. Review the generated DEG, GO, KEGG, and visualization outputs.

Example:

```r
project_folder2 <- "path/to/Project2_RNAseq"
```

The script uses:

```r
set.seed(123)
```

This makes the simulated dataset reproducible when the same R and package environment is used.

## Differential-Expression Criteria

Genes are classified as significant when they satisfy:

```text
Adjusted p-value < 0.05
|log2FoldChange| > 1
```

The Normal group is used as the reference level.

The contrast is therefore:

```text
Tumor vs Normal
```

Positive log2 fold changes indicate higher expression in the simulated tumor group.

Negative log2 fold changes indicate lower expression in the simulated tumor group.

## Functional Enrichment

Significant genes that can be mapped from gene symbols to Entrez identifiers are used for:

* GO Biological Process enrichment using `clusterProfiler::enrichGO()`
* KEGG pathway enrichment using `clusterProfiler::enrichKEGG()`

The enrichment outputs are saved as CSV files for further interpretation and reuse.

## Reproducibility and Current Limitations

This repository is intended as a reproducible educational and portfolio workflow.

Current limitations include:

* The count matrix is simulated rather than generated from real sequencing reads
* The pipeline begins at the gene-count stage
* FASTQ quality control, trimming, alignment, pseudoalignment, and transcript quantification are not included
* The analysis script currently contains a user-specific local path
* Biological findings are demonstrations based on simulation and should not be interpreted as experimentally validated results

These limitations are stated explicitly to keep the scope of the project transparent.

## Planned Improvements

Future development may include:

* Analysis of public RNA-seq datasets from GEO or SRA
* Configuration-based input paths
* `renv` environment management
* Modular reusable R functions
* Automated figure generation
* Automated reporting
* Workflow testing
* GitHub Actions for reproducibility checks
* Integration of FASTQ preprocessing and quantification
* Expansion into multi-omics analysis workflows

## Intended Use

This repository may be useful for:

* Students learning RNA-seq analysis
* Researchers developing DESeq2 workflows
* Training in transcriptomic data visualization
* Reproducible bioinformatics education
* Adaptation into larger genomics and multi-omics pipelines

## Author

Stephen Opoku Asante
University of Cape Coast
Cape Coast, Ghana

## Contributions

Suggestions, issues, and pull requests that improve reproducibility, documentation, code quality, or scientific interpretation are welcome.

## Disclaimer

This project is intended for education, research training, and computational workflow development.

The simulated results must not be used for diagnosis, treatment decisions, or other clinical purposes.
