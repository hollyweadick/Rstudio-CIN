library(GEOquery)
library(limma)
library(hgu133plus2.db)
library(dplyr)
# 1. Retrieve expression data and metadata
gse <- getGEO("GSE63514", GSEMatrix = TRUE)
gse_eset <- gse[[1]]

# 2.Extract expression matrix & metadata
exprs_matrix <- exprs(gse_eset)
metadata <- pData(gse_eset)
# 3. Create Sample Groups based on Metadata
# Search for group definitions in title or characteristics column
group_info <- metadata$characteristics_ch1
# 4. Inspect the raw characteristics strings
raw_characteristics <- as.character(metadata$characteristics_ch1)
sample_groups <- case_when(
  grepl("normal", raw_characteristics, ignore.case = TRUE) ~ "Normal",
  grepl("low grade", raw_characteristics, ignore.case = TRUE) ~ "Low_CIN",
  grepl("moderate grade", raw_characteristics, ignore.case = TRUE) ~ "High_CIN", # CIN2
  grepl("high grade", raw_characteristics, ignore.case = TRUE) ~ "High_CIN",     # CIN3
  grepl("carcinoma|cancer", raw_characteristics, ignore.case = TRUE) ~ "Cancer",
  TRUE ~ "Unclassified"
)
# 5. Check Parsed Sample Distribution
print("Parsed Sample Counts per Group:")
print(table(sample_groups))
# 6. Filter for Normal vs. High_CIN (Moderate + High Grade Lesions)
valid_samples <- sample_groups %in% c("Normal", "High_CIN")
exprs_sub <- exprs_matrix[, valid_samples]
group_factor <- factor(sample_groups[valid_samples], levels = c("Normal", "High_CIN"))
# 7. Differential Expression Model (limma)
design <- model.matrix(~ group_factor)
colnames(design) <- c("Intercept", "High_CIN_vs_Normal")
fit <- lmFit(exprs_sub, design)
fit <- eBayes(fit)
# 8. Extract Top Results
top_results <- topTable(fit, coef = "High_CIN_vs_Normal", number = Inf, adjust.method = "BH")
# 9. Map Gene Symbols from GEO Metadata
feature_info <- fData(gse_eset)
top_results$GeneSymbol <- feature_info[rownames(top_results), "Gene Symbol"]
# 10. Filter for Significant Differentially Expressed Genes (DEGs)
sig_degs <- top_results %>%
  filter(!is.na(GeneSymbol) & GeneSymbol != "") %>%
  filter(adj.P.Val < 0.05 & abs(logFC) > 1)

gene_logFC_AveExpr <- top_results %>%
  select(GeneSymbol, logFC, AveExpr)

head(gene_logFC_AveExpr)
print(gene_logFC_AveExpr)

write.csv(gene_logFC_AveExpr)
"Gene_ID_logFC_AveExpr.csv", row.names = FALSE)

#top 150 up and down DEG
top150_up <- sig_degs %>%
  filter(logFC > 1) %>%
  arrange(desc(logFC)) %>%
  slice_head(n = 150)

top150_down <- sig_degs %>%
  filter(logFC < -1) %>%
  arrange(logFC) %>%
  slice_head(n = 150)

top150_up_logFC <- top150_up %>%
  tibble::rownames_to_column("GeneID") %>%
  select(GeneID, logFC)

top150_down_logFC <- top150_down %>%
  tibble::rownames_to_column("GeneID") %>%
  select(GeneID, logFC)

#highest positive LogFC
write.csv(top150_up_logFC, "Top150_Upregulated_DEGs.csv", row.names = FALSE)

#highest negative LogFc
write.csv(top150_down_logFC, "Top150_Downregulated_DEGs.csv", row.names = FALSE)

top10_up <- sig_degs %>%
  filter(logFC > 1) %>%
  group_by(GeneSymbol) %>%
  slice_max(order_by = logFC, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(desc(logFC)) %>%
  slice_head(n = 10) %>%
  select(GeneSymbol, logFC, adj.P.Val)

print(top10_up)
write.csv(top10_up, "Top10_Upregulated_DEGs.csv", row.names = FALSE)


top10_down <- sig_degs %>%
  filter(logFC < -1) %>%
  group_by(GeneSymbol) %>%
  slice_min(order_by = logFC, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  arrange(logFC) %>%
  slice_head(n = 10) %>%
  select(GeneSymbol, logFC, adj.P.Val)

print(top10_down)
write.csv(top10_down, "Top10_Downregulated_DEGs.csv", row.names = FALSE)
