library(TCGAbiolinks)
library(survminer)
library(survival)
library(SummarizedExperiment)
library(tidyverse)
library(DESeq2)
library(apeglm)

# Load and prepare TCGA dataset
query_brca_all <- GDCquery(project = "TCGA-BRCA",
                           data.category = "Transcriptome Profiling",
                           experimental.strategy = "RNA-Seq",
                           workflow.type = "STAR - Counts",
                           data.type = "Gene Expression Quantification",
                           sample.type = c("Primary Tumor", "Solid Tissue Normal"),
                           access = "open")

output_brca <- getResults(query_brca_all)
table(output_brca$sample_type)

#GDCdownload(query_brca_all)

tcga_brca_data <- GDCprepare(query_brca_all, summarizedExperiment = TRUE)

# Filter out samples with missing gender and only Tumor samples
coldata_df <- as.data.frame(colData(tcga_brca_data))

coldata <- coldata_df %>%
  filter(gender == "female")  %>%
  filter(sample_type == "Primary Tumor")

tcga_brca_data <- tcga_brca_data[, colnames(tcga_brca_data) %in% coldata$barcode]
coldata <- as.data.frame(colData(tcga_brca_data))

# Expression data 
brca_matrix <- assay(tcga_brca_data, "unstranded")

# Make OS columns
coldata$OS_STATUS <- ifelse(coldata$vital_status == "Alive", 0, 1)
coldata$OS_MONTHS <- ifelse(coldata$vital_status == "Alive", 
                      as.numeric(coldata$paper_days_to_last_followup),
                      as.numeric(coldata$paper_days_to_death))
coldata$OS_MONTHS <- abs(coldata$OS_MONTHS) / 30.44

# save 
saveRDS(brca_matrix, "brca_matrix_all.rds")
saveRDS(coldata, "coldata_all.rds")

####################################################################################
# Extract expression data
gse_expr_data <-  readRDS("brca_matrix_all.rds")

# Get sample metadata
gse_metadata <- readRDS("coldata_all.rds")

# Remove NA and 0 values from gse_metadata$OS_MONTHS
gse_metadata <- gse_metadata %>%
  filter(!is.na(OS_MONTHS) & OS_MONTHS > 0)

# Keep only the patients that remain in the filtered metadata
valid_patients <- gse_metadata$barcode  

# Filter columns in gse_expr_data based on valid patients
gse_expr_data <- gse_expr_data[, colnames(gse_expr_data) %in% valid_patients]

# ENSEMBL IDs to SYMBOL 
library(org.Hs.eg.db)
ensembl_ids <- sub("\\..*", "", rownames(gse_expr_data))
# Map probe IDs (e.g., "1007_s_at") to gene symbols
gene_symbols <- mapIds(org.Hs.eg.db, 
                       keys = ensembl_ids,  
                       column = "SYMBOL",              
                       keytype = "ENSEMBL",             
                       multiVals = "first")

# Check the first few mappings
head(gene_symbols)
# Replace the row names with the gene symbols
rownames(gse_expr_data) <- gene_symbols

# Check the updated row names
head(rownames(gse_expr_data))
# Remove rows with unmapped genes (NA values)
gse_expr_data <- gse_expr_data[!is.na(rownames(gse_expr_data)), ]

# Check the updated data
head(gse_expr_data)

# Filter expression data for selected genes (from LASSO model)
validation_expr_data <- gse_expr_data[rownames(gse_expr_data) %in% selected_genes, ]

# Predict risk scores using the same coefficients from LASSO
risk_score_validation <- rowSums(t(validation_expr_data) * as.numeric(lasso_coefficients[selected_genes, 1]))

#cor(risk_score_validation, gse_metadata$OS_MONTHS, method = "spearman")

# Assign risk groups based on cutoff from previous analysis
gse_metadata$risk_score <- risk_score_validation

library(dplyr)

# Find the optimal cutoff for risk score
cutpoint <- surv_cutpoint(
  data = gse_metadata,
  time = "OS_MONTHS",
  event = "OS_STATUS",
  variables = "risk_score"
)

cutpoint <- cutpoint[["cutpoint"]][["cutpoint"]]
gse_metadata$risk_group <- ifelse(gse_metadata$risk_score > cutpoint, "High", "Low")


# Perform Kaplan-Meier survival analysis in validation dataset
fit_validation <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ risk_group, data = gse_metadata)

# Plot Kaplan-Meier curve
km_plot_validation <- ggsurvplot(
  fit_validation,
  data = gse_metadata,
  pval = TRUE,
  risk.table = TRUE,
  title = "Kaplan-Meier Curve for High vs Low Risk Groups (Validation)",
  xlab = "Time (Months)",
  ylab = "Survival Probability",
  legend.title = "Risk Group",
  palette = c("#2E9FDF", "#E74C3C")
)

# Save KM plot
pdf("TCGA_km_curve.pdf")
print(km_plot_validation)
dev.off()

library(ggplot2)

# Sort patients by risk score
gse_metadata <- gse_metadata[order(gse_metadata$risk_score), ]
gse_metadata$num <- 1:nrow(gse_metadata)  # Rank patients

# Plot Risk Score Distribution
pdf("TCGA_risk_score_distribution.pdf")
ggplot(gse_metadata, aes(x = num, y = risk_score, color = risk_group)) +
  geom_point() +
  geom_vline(xintercept = which.min(abs(gse_metadata$risk_score - cutpoint)), 
             linetype = "dashed") +
  labs(x = "num", y = "riskScore") +
  theme_minimal() +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C"))
dev.off()


library(timeROC)

# Time-dependent ROC
roc_results <- timeROC(T = gse_metadata$OS_MONTHS, 
                       delta = gse_metadata$OS_STATUS, 
                       marker = gse_metadata$risk_score,
                       cause = 1, times = c(12, 36, 60))

# Plot ROC Curves
pdf("TCGA_ROC_curves.pdf")
plot(roc_results, time = 12, col = "#2E9FDF", lwd = 2, lty = 1)
plot(roc_results, time = 36, col = "#E74C3C", lwd = 2, lty = 2, add = TRUE)
plot(roc_results, time = 60, col = "#27AE60", lwd = 2, lty = 3, add = TRUE)
legend("bottomright", legend = c("1 year", "3 years", "5 years"),
       col = c("#2E9FDF", "#E74C3C", "#27AE60"), lty = 1:3, cex = 0.8)
dev.off()

# Load required library
library(ggplot2)

# Perform PCA on selected gene expression matrix
pca_res <- prcomp(t(validation_expr_data), scale. = TRUE)

# Create a data frame for PCA results
pca_data <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  RiskGroup = gse_metadata$risk_group
)

# Plot PCA using ggplot2
pdf("TCGA_pca.pdf")
ggplot(pca_data, aes(x = PC1, y = PC2, color = RiskGroup)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(title = "PCA Plot of Patients", x = "PC1", y = "PC2", color = "Risk Group") +
  theme_minimal() +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C"))
dev.off()

library(Rtsne)

# Perform t-SNE
tsne_res <- Rtsne(as.matrix(t(validation_expr_data)), dims = 2, perplexity = 5)

# Add results to clinical data
gse_metadata$tSNE1 <- tsne_res$Y[, 1]
gse_metadata$tSNE2 <- tsne_res$Y[, 2]

# Plot t-SNE
pdf("TCGA_tsne.pdf")
ggplot(gse_metadata, aes(x = tSNE1, y = tSNE2, color = risk_group)) +
  geom_point(alpha = 0.8) +
  labs(x = "tSNE1", y = "tSNE2") +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C")) +
  theme_minimal()
dev.off()

