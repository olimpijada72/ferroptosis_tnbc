library(GEOquery)

# Download and load GSE42568 dataset
gse42568 <- getGEO("GSE42568", GSEMatrix = TRUE, AnnotGPL = TRUE)[[1]]

# Extract expression data
gse_expr_data <- exprs(gse42568)

# Get sample metadata
gse_metadata <- pData(gse42568)

# Filter out patients with "normal breast" tissue type in "tissue:ch1"
gse_metadata <- gse_metadata[gse_metadata$`tissue:ch1` != "normal breast", ]

# Filter expression data based on the patients remaining after filtering metadata
gse_expr_data <- gse_expr_data[, colnames(gse_expr_data) %in% rownames(gse_metadata)]

library(hgu133plus2.db)
# Map probe IDs (e.g., "1007_s_at") to gene symbols
gene_symbols <- mapIds(hgu133plus2.db, 
                       keys = rownames(gse_expr_data),  # Probe IDs
                       column = "SYMBOL",               # Gene symbols
                       keytype = "PROBEID",             # ID type
                       multiVals = "first")             # If multiple symbols, take the first one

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

# Convert row names into a column
validation_expr_data <- as.data.frame(validation_expr_data) %>%
  rownames_to_column("Gene") 

library(stringr)
# Ensure the row names are stored as a column before modification
validation_expr_data <- validation_expr_data %>%
  as.data.frame() %>%
  mutate(Gene = str_replace(Gene, "\\.\\d+$", "")) %>%  # Remove ".1", ".2", etc.
  group_by(Gene) %>%
  summarise(across(everything(), mean, .groups = "drop")) %>%
  column_to_rownames("Gene")


# Predict risk scores using the same coefficients from LASSO
risk_score_validation <- rowSums(t(validation_expr_data) * as.numeric(lasso_coefficients[selected_genes, 1]))

# Assign risk groups based on cutoff from previous analysis
gse_metadata$risk_score <- -risk_score_validation

gse_metadata$OS_STATUS <- as.numeric(gsub(":.*", "", gse_metadata$`overall survival event:ch1`))
gse_metadata$OS_MONTHS <- as.numeric(gse_metadata$`overall survival time_days:ch1`)

#cor(gse_metadata$risk_score, gse_metadata$OS_MONTHS, method = "spearman")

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
pdf("GSE42568_km_curve.pdf")
print(km_plot_validation)
dev.off()

library(ggplot2)

# Sort patients by risk score
gse_metadata <- gse_metadata[order(gse_metadata$risk_score), ]
gse_metadata$num <- 1:nrow(gse_metadata)  # Rank patients

# Plot Risk Score Distribution
pdf("GSE42568_risk_score_distribution.pdf")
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
pdf("GSE42568_ROC_curves.pdf")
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
pdf("GSE42568_pca.pdf")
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
pdf("GSE42568_tsne.pdf")
ggplot(gse_metadata, aes(x = tSNE1, y = tSNE2, color = risk_group)) +
  geom_point(alpha = 0.8) +
  labs(x = "tSNE1", y = "tSNE2") +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C")) +
  theme_minimal()
dev.off()


