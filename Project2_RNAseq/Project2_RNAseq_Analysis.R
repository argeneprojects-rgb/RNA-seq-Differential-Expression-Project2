
# ============================================================
# PROJECT 2: RNA-seq DIFFERENTIAL EXPRESSION ANALYSIS
# Author: Stephen Opoku Asante
# Institution: University of Cape Coast, Ghana
# Date: April 2026
# ============================================================

rm(list = ls())
library(tidyverse)
library(DESeq2)
library(pheatmap)
library(RColorBrewer)
library(clusterProfiler)
library(org.Hs.eg.db)
library(officer)
library(flextable)

project_folder2 <- "C:/Users/Stephen Opoku Asante/Desktop/Project2_RNAseq"
dir.create(project_folder2, showWarnings = FALSE)
dir.create(paste0(project_folder2, "/plots"), showWarnings = FALSE)
setwd(project_folder2)

# SECTION 1: SIMULATE COUNT MATRIX
set.seed(123)
n_genes   <- 2000
n_samples <- 20

sample_names <- c(paste0("Tumor_", 1:10),
                  paste0("Normal_", 1:10))

real_genes <- c(
  "MYC","KRAS","EGFR","VEGFA","CDK4",
  "MDM2","BCL2","CCND1","FOS","JUN",
  "TP53","BRCA1","BRCA2","RB1","PTEN",
  "APC","VHL","CDKN2A","MLH1","CASP3",
  "GAPDH","ACTB","B2M","HPRT1","TBP"
)

background_genes2 <- paste0("GENE_", 1:(n_genes - length(real_genes)))
all_genes <- c(real_genes, background_genes2)

baseline_means <- c(rep(500,10), rep(800,10), rep(5000,5),
                    round(rexp(length(background_genes2),
                               rate=1/200)+10))

count_matrix <- matrix(0, nrow=length(all_genes),
                        ncol=n_samples)
rownames(count_matrix) <- all_genes
colnames(count_matrix) <- sample_names

for (i in 1:length(all_genes)) {
  gene     <- all_genes[i]
  baseline <- baseline_means[i]
  for (j in 1:n_samples) {
    is_tumor <- j <= 10
    if (gene %in% c("MYC","KRAS","EGFR","VEGFA","CDK4",
                     "MDM2","BCL2","CCND1","FOS","JUN")) {
      multiplier <- ifelse(is_tumor, runif(1,3,8), 1)
    } else if (gene %in% c("TP53","BRCA1","BRCA2","RB1",
                             "PTEN","APC","VHL","CDKN2A",
                             "MLH1","CASP3")) {
      multiplier <- ifelse(is_tumor, runif(1,0.15,0.35), 1)
    } else if (gene %in% c("GAPDH","ACTB","B2M","HPRT1","TBP")) {
      multiplier <- runif(1, 0.9, 1.1)
    } else {
      multiplier <- runif(1, 0.7, 1.4)
    }
    count_matrix[i,j] <- rnbinom(1, mu=baseline*multiplier, size=10)
  }
}

# SECTION 2: QUALITY CONTROL
col_data <- data.frame(
  sample    = sample_names,
  condition = c(rep("Tumor",10), rep("Normal",10)),
  row.names = sample_names
)
col_data$condition <- factor(col_data$condition,
                              levels = c("Normal","Tumor"))

dds <- DESeqDataSetFromMatrix(countData = count_matrix,
                               colData   = col_data,
                               design    = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= 3
dds  <- dds[keep,]
vsd  <- vst(dds, blind = TRUE)

# PCA
pca_data    <- plotPCA(vsd, intgroup="condition", returnData=TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

ggplot(pca_data, aes(x=PC1, y=PC2, color=condition, label=name)) +
  geom_point(size=5, alpha=0.8) +
  geom_text(vjust=-0.8, size=3) +
  scale_color_manual(values=c("Normal"="steelblue","Tumor"="tomato")) +
  labs(title="PCA — Tumor vs Normal",
       x=paste0("PC1: ",percent_var[1],"% variance"),
       y=paste0("PC2: ",percent_var[2],"% variance")) +
  theme_minimal()

# SECTION 3: DESEQ2 ANALYSIS
dds    <- DESeq(dds)
res    <- results(dds, contrast=c("condition","Tumor","Normal"), alpha=0.05)
res_df <- as.data.frame(res) %>%
  rownames_to_column("gene") %>%
  as_tibble() %>%
  arrange(padj)

sig_genes  <- res_df %>% filter(padj < 0.05, abs(log2FoldChange) > 1)
up_genes   <- sig_genes %>% filter(log2FoldChange > 1)
down_genes <- sig_genes %>% filter(log2FoldChange < -1)

cat("Significant DEGs:", nrow(sig_genes), "
")
cat("Upregulated:     ", nrow(up_genes), "
")
cat("Downregulated:   ", nrow(down_genes), "
")

# SECTION 4: VISUALIZATION
volcano_data <- res_df %>%
  mutate(
    significance = case_when(
      padj < 0.05 & log2FoldChange >  1 ~ "Up in Tumor",
      padj < 0.05 & log2FoldChange < -1 ~ "Down in Tumor",
      TRUE ~ "Not Significant"),
    neg_log_p = pmin(-log10(padj), 50),
    label = ifelse(gene %in% c("MYC","KRAS","EGFR","VEGFA",
                                "CDK4","JUN","CCND1","BCL2",
                                "MDM2","TP53","BRCA1","PTEN",
                                "RB1","CASP3","CDKN2A"),
                   gene, NA)
  )

ggplot(volcano_data, aes(x=log2FoldChange, y=neg_log_p,
                          color=significance)) +
  geom_point(alpha=0.6, size=2) +
  geom_text(aes(label=label), vjust=-0.8, size=3,
            fontface="bold", na.rm=TRUE) +
  scale_color_manual(values=c("Up in Tumor"="tomato",
                               "Down in Tumor"="steelblue",
                               "Not Significant"="gray70")) +
  geom_hline(yintercept=-log10(0.05), linetype="dashed") +
  geom_vline(xintercept=c(-1,1), linetype="dashed") +
  labs(title="Volcano Plot — Tumor vs Normal",
       x="Log2 Fold Change", y="-Log10 Adjusted P-value") +
  theme_minimal()

# SECTION 5: PATHWAY ENRICHMENT
all_sig_entrez <- bitr(sig_genes$gene, fromType="SYMBOL",
                        toType="ENTREZID", OrgDb=org.Hs.eg.db)

ego <- enrichGO(gene=all_sig_entrez$ENTREZID,
                 OrgDb=org.Hs.eg.db, ont="BP",
                 pAdjustMethod="BH",
                 pvalueCutoff=0.05, readable=TRUE)

ekegg <- enrichKEGG(gene=all_sig_entrez$ENTREZID,
                     organism="hsa", pvalueCutoff=0.05)

print(dotplot(ego, showCategory=15,
              title="Top 15 GO Biological Processes"))
print(dotplot(ekegg, showCategory=15,
              title="Top 15 KEGG Pathways"))

# SECTION 6: SAVE FILES
write.csv(res_df,
          paste0(project_folder2,"/Project2_all_DEG_results.csv"),
          row.names=FALSE)
write.csv(sig_genes,
          paste0(project_folder2,"/Project2_significant_DEGs.csv"),
          row.names=FALSE)
write.csv(as.data.frame(ego),
          paste0(project_folder2,"/Project2_GO_enrichment.csv"),
          row.names=FALSE)
write.csv(as.data.frame(ekegg),
          paste0(project_folder2,"/Project2_KEGG_pathways.csv"),
          row.names=FALSE)

cat("Project 2 Complete! All files saved.
")

