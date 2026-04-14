# RNA-seq Differential Expression Analysis — Project 2
**Bioinformatics Portfolio | University of Cape Coast, Ghana**

## Author
Stephen Opoku Asante
University of Cape Coast, Cape Coast, Ghana

## Overview
End-to-end RNA-seq differential expression pipeline
identifying transcriptomic differences between tumor
and normal tissue samples.

## Study Design
- 20 samples: 10 tumor vs 10 normal tissue
- 2000 genes simulated across all samples
- Negative binomial distribution (realistic RNA-seq model)

## Pipeline
1. Count matrix simulation
2. Quality control (PCA + sample distance heatmap)
3. DESeq2 differential expression analysis
4. Volcano plot + expression heatmap
5. GO and KEGG pathway enrichment

## Key Findings
- Total significant DEGs: 20
- Upregulated in tumor: 10 (MYC, EGFR, KRAS, VEGFA...)
- Downregulated in tumor: 10 (TP53, BRCA1, PTEN, RB1...)
- GO terms enriched: 867
- KEGG pathways enriched: 107

## Drug Targets Identified
| Gene | Drug | Cancer Type |
|------|------|------------|
| EGFR | Erlotinib | Lung cancer |
| BCL2 | Venetoclax | Leukaemia |
| CDK4 | Palbociclib | Breast cancer |
| VEGFA | Bevacizumab | Multiple cancers |

## Tools
R 4.5.2 | DESeq2 | clusterProfiler | ggplot2
pheatmap | org.Hs.eg.db | tidyverse | officer

## Files
- Project2_Report.docx — full analysis report
- Project2_all_DEG_results.csv — all tested genes
- Project2_significant_DEGs.csv — significant DEGs
- Project2_GO_enrichment.csv — GO results
- Project2_KEGG_pathways.csv — KEGG results
- plots/ — all 6 publication figures

