library(cBioPortalData)

cbio <- cBioPortal()
brca_data <- cBioDataPack("brca_metabric", ask = FALSE)
brca_mrna <- brca_data@ExperimentList@listData[["mrna_illumina_microarray"]]

clinical_data <- clinicalData(cbio, "brca_metabric")

# Filter clinical data for Normal and Basal subtypes
filtered_clinical <- clinical_data[clinical_data$CLAUDIN_SUBTYPE %in% c("Normal", "Basal"), ]

# Take expression matrix from SE object
expr_data <- as.data.frame(assay(brca_mrna))

# Filter the columns of expr_data based on patient IDs in filtered_clinical
filtered_expr_data <- expr_data[, colnames(expr_data) %in% filtered_clinical$patientId]

# Differential Gene Expression 
library(limma)

# Extract subtype information
subtypes <- filtered_clinical$CLAUDIN_SUBTYPE
names(subtypes) <- filtered_clinical$patientId

# Ensure subtypes align with expression data
subtypes <- subtypes[colnames(filtered_expr_data)]

# Create a design matrix for Basal vs Normal comparison
group <- factor(subtypes, levels = c("Normal", "Basal"))
design <- model.matrix(~ group)
colnames(design) <- c("Normal", "BasalvsNormal")

# Fit the linear model
fit <- lmFit(filtered_expr_data, design)

# Perform eBayes to calculate statistics
fit <- eBayes(fit)

# Extract the top DEGs (adjust for FDR)
deg_results <- topTable(fit, coef = "BasalvsNormal", number = Inf, adjust.method = "BH")

# Filter DEGs by FDR < 0.05 and |log2 fold change| > 1
significant_degs <- deg_results[deg_results$adj.P.Val < 0.05 & abs(deg_results$logFC) > 1, ]

# Save results to file
write.csv(significant_degs, "Basal_vs_Normal_DEGs.csv", row.names = TRUE)

# Load ferroptosis markers
markeri_spojeni <- read.csv("markeri_spojeni.csv")

ferroptosis_degs <- intersect(rownames(significant_degs), markeri_spojeni$x)
significant_fer_deg_genes <- significant_degs[rownames(significant_degs) %in% ferroptosis_degs,]
write.csv(significant_fer_deg_genes, "Basal_vs_Normal_significant_fer_deg_genes.csv", row.names = TRUE)

# Load necessary libraries
library(pheatmap)

# Extract expression data for the significant ferroptosis DEGs
ferroptosis_expr_data <- filtered_expr_data[rownames(filtered_expr_data) %in% ferroptosis_degs, ]

# Optional: Scale the expression data (center and scale) for better visualization
scaled_expr_data <- t(scale(t(ferroptosis_expr_data)))

# Reorder samples by groups (Basal vs Normal)
group_order <- order(subtypes)  # Order samples by subtypes (Normal vs Basal)
ordered_expr_data <- scaled_expr_data[, group_order]
ordered_subtypes <- subtypes[group_order]

# Create a heatmap for the ferroptosis DEGs
p <- pheatmap(
  ordered_expr_data, # Use the ordered expression data
  cluster_rows = TRUE,   # Cluster rows (genes)
  cluster_cols = FALSE,  # Do not cluster columns (samples)
  show_rownames = TRUE,  # Show gene names on the side
  show_colnames = FALSE, # Hide sample names
  annotation_col = data.frame(Group = ordered_subtypes), # Group annotation (Normal vs Basal)
  annotation_colors = list(Group = c("Normal" = "blue", "Basal" = "red")), # Colors for groups
  color = colorRampPalette(c("blue", "white", "red"))(50),
  main = "Heatmap of Ferroptosis DEGs",  # Title of the heatmap
  fontsize = 10, # Adjust font size
  legend = TRUE  # Show legend for color scale
)

ggsave("Basal_vs_Normal_ferroptosis_deg_heatmap.png", plot = p, width = 10, height = 8)

# Univariate Cox Analysis
library(survival)

# Filter clinical data for Basal subtype only
basal_clinical <- filtered_clinical[filtered_clinical$CLAUDIN_SUBTYPE %in% "Basal", ]

# Filter the columns of expr_data based on patient IDs in basal_clinical
basal_expr_data <- filtered_expr_data[, colnames(filtered_expr_data) %in% basal_clinical$patientId]


# Extract just the numeric part (0 or 1) from the OS Status column
basal_clinical$OS_STATUS <- gsub(":.*", "", basal_clinical$OS_STATUS)

# Convert the result to numeric
basal_clinical$OS_STATUS <- as.numeric(basal_clinical$OS_STATUS)
basal_clinical$OS_MONTHS <- as.numeric(basal_clinical$OS_MONTHS)

# Run univariate Cox regression for each DEG

univ_results <- data.frame(Gene = character(),
                           HR = numeric(),
                           HR_lower = numeric(),
                           HR_upper = numeric(),
                           p.value = numeric(),
                           stringsAsFactors = FALSE)

basal_expr_data <- as.matrix(basal_expr_data)

# Run univariate Cox regression
for (gene in rownames(basal_expr_data)) {
  cox_model <- coxph(Surv(basal_clinical$OS_MONTHS, basal_clinical$OS_STATUS) ~ basal_expr_data[gene, ], data = basal_clinical)
  # Get the hazard ratio (HR) and p-value from the Cox model
  hr_value <- exp(coef(cox_model))
  p_value <- summary(cox_model)$coefficients[5]
  
  # Get the confidence interval for HR (95% CI)
  hr_confint <- confint(cox_model)
  hr_lower <- exp(hr_confint[1])  # Lower bound of HR
  hr_upper <- exp(hr_confint[2])  # Upper bound of HR
  
  # Append the results to the data frame
  univ_results <- rbind(univ_results,
                        data.frame(Gene = gene,
                                   HR = hr_value,
                                   HR_lower = hr_lower,
                                   HR_upper = hr_upper,
                                   p.value = p_value))
}

# Save results
write.csv(univ_results, "Basal_univariate_cox_results.csv", row.names = FALSE)

#filter significant genes
significant_cox_genes <- univ_results %>%
  filter(p.value < 0.05)
write.csv(significant_cox_genes, "Basal_univariate_cox_results_significant.csv", row.names = FALSE)

#filter genes that are ferroptosis markers and significant
ferroptosis_prognostic_genes <- intersect(significant_cox_genes$Gene, markeri_spojeni$x)
significant_fer_cox_genes <- significant_cox_genes[significant_cox_genes$Gene %in% ferroptosis_prognostic_genes,]
write.csv(significant_fer_cox_genes, "Basal_univariate_cox_fer_results_significant.csv", row.names = FALSE)

intersect_genes <- intersect(ferroptosis_degs, ferroptosis_prognostic_genes)

library(forestplot)
# Filter the significant results for the forest plot
forest_data <- significant_fer_cox_genes[, c("Gene", "HR", "HR_lower", "HR_upper", "p.value")]

# Prepare the HR_label and include it in the forest plot
forest_data$HR_label <- paste0(round(forest_data$HR, 2), " (", 
                               round(forest_data$HR_lower, 2), " - ", 
                               round(forest_data$HR_upper, 2), ")")

# Add the p-values to the HR_label
forest_data$p_value_label <- paste0("p = ", format(forest_data$p.value, digits = 2))

# Create a matrix for the labeltext with Gene, HR_label, and p_value_label in separate columns
label_matrix <- cbind(forest_data$Gene, forest_data$HR_label, forest_data$p_value_label)


# Create the forest plot with the updated labeltext
pdf("Basal_forest_plot.pdf")
forestplot(
  labeltext = label_matrix,  # Use Gene, HR_label, and p_value_label in separate columns
  mean = forest_data$HR,
  lower = forest_data$HR_lower,
  upper = forest_data$HR_upper,
  is.summary = rep(FALSE, nrow(forest_data)),
  xlab = "Hazard Ratio (95% CI)",
  zero = 1,  # Line for no effect (HR = 1)
  boxsize = 0.1,
  col = fpColors(box = "blue", line = "black", summary = "black"),
  graph.pos = 2,
  txt_gp = fpTxtGp(label = gpar(cex = 0.8), xlab = gpar(cex = 0.9))  # Adjust text size
)
dev.off()


# Venn Diagram of 2 sets of genes

library(VennDiagram)
set1 <- ferroptosis_degs
set2 <- ferroptosis_prognostic_genes
pdf("Basal_venn_diagram.pdf")
# Plot Venn Diagram
venn.plot <- draw.pairwise.venn(
  area1 = length(set1),                         # Size of set1
  area2 = length(set2),                         # Size of set2
  cross.area = length(intersect(set1, set2)),   # Overlap between sets
  category = c("DEGs", "Prognostic Genes"),     # Labels
  fill = c("blue", "green"),                    # Colors
  cex = 1.5,                                    # Font size for numbers
  cat.cex = 1.5,                                # Font size for category labels
  cat.pos = c(0, 0),                            # Position of category labels
  cat.dist = c(0.05, 0.05),                     # Distance of labels from circles
  euler.d = FALSE,                              # Use Venn diagram style, not Euler
  scaled = FALSE                                # Equal area circles
)
grid.draw(venn.plot)
dev.off()

# LASSO regularization Cox analysis 

library(glmnet)

lasso_genes <- union(ferroptosis_prognostic_genes, ferroptosis_degs)

expr_matrix_ferroptosis <- basal_expr_data[lasso_genes, , drop = FALSE]

expr_matrix_ferroptosis <- t(expr_matrix_ferroptosis)

# Prepare survival data for LASSO
surv_data <- Surv(basal_clinical$OS_MONTHS, basal_clinical$OS_STATUS)

# Perform LASSO regression using the Cox proportional hazards model
lasso_model <- cv.glmnet(expr_matrix_ferroptosis, surv_data, family = "cox", alpha = 1)
pdf(file = "basal_lasso_coefficients_plot.pdf")
plot(lasso_model$glmnet.fit, xvar = "lambda", label = TRUE)
dev.off()

pdf(file = "basal_lasso_model_plot.pdf")
plot(lasso_model)
dev.off()

# The best lambda (regularization parameter) found by cross-validation
best_lambda <- lasso_model$lambda.min

lasso_coefficients <- coef(lasso_model, s = best_lambda)
selected_genes <- rownames(lasso_coefficients)[lasso_coefficients[, 1] != 0]

# Step 6: Save selected genes
selected_genes_data <- data.frame(
  Gene = selected_genes,
  Coefficient = as.numeric(lasso_coefficients[lasso_coefficients != 0])
)

write.csv(selected_genes_data, "Basal_selected_genes_lasso_deg_prognostic.csv", row.names = FALSE)


# Create a matrix of the gene expressions for the selected genes
selected_expression_matrix <- expr_matrix_ferroptosis[, selected_genes]

# Calculate the risk score
risk_score <- rowSums(selected_expression_matrix * as.numeric(lasso_coefficients[selected_genes, 1]))

# You can now use the risk score for further analysis like survival curves
basal_clinical$risk_score <- -risk_score

library(survminer)

# Find the optimal cutoff for risk score
cutpoint <- surv_cutpoint(
  data = basal_clinical,
  time = "OS_MONTHS",
  event = "OS_STATUS",
  variables = "risk_score"
)

cutpoint <- cutpoint[["cutpoint"]][["cutpoint"]]

# Step 2: Create a binary risk group based on the optimal cutoff
basal_clinical$risk_group <- ifelse(basal_clinical$risk_score > cutpoint, 
                                    "High", "Low")

# Convert risk_group into a factor
basal_clinical$risk_group <- factor(basal_clinical$risk_group, levels = c("Low", "High"))

# Step 3: Fit Kaplan-Meier survival curves
fit <- survfit(Surv(OS_MONTHS, OS_STATUS) ~ risk_group, data = basal_clinical)

# Step 4: Plot Kaplan-Meier survival curves
km_plot <- ggsurvplot(
  fit,
  data = basal_clinical,
  pval = TRUE,              # Display p-value
  risk.table = TRUE,        # Include risk table
  title = "Kaplan-Meier Curve for High vs Low Risk Groups",
  xlab = "Time (Months)",
  ylab = "Survival Probability",
  legend.title = "Risk Group",
  palette = c("#2E9FDF", "#E74C3C")  # Blue for Low, Red for High
)

# Print KM plot
pdf("Basal_km_curve.pdf")
print(km_plot)
dev.off()

library(ggplot2)

# Sort patients by risk score
basal_clinical <- basal_clinical[order(basal_clinical$risk_score), ]
basal_clinical$num <- 1:nrow(basal_clinical)  # Rank patients

# Plot Risk Score Distribution
pdf("Basal_risk_score_distribution.pdf")
ggplot(basal_clinical, aes(x = num, y = risk_score, color = risk_group)) +
  geom_point() +
  geom_vline(xintercept = which.min(abs(basal_clinical$risk_score - cutpoint)), 
             linetype = "dashed") +
  labs(x = "num", y = "riskScore") +
  theme_minimal() +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C"))
dev.off()


library(timeROC)

# Time-dependent ROC
roc_results <- timeROC(T = basal_clinical$OS_MONTHS, 
                       delta = basal_clinical$OS_STATUS, 
                       marker = basal_clinical$risk_score,
                       cause = 1, times = c(12, 36, 60))

# Plot ROC Curves
pdf("Basal_ROC_curves.pdf")
plot(roc_results, time = 12, col = "#2E9FDF", lwd = 2, lty = 1)
plot(roc_results, time = 36, col = "#E74C3C", lwd = 2, lty = 2, add = TRUE)
plot(roc_results, time = 60, col = "#27AE60", lwd = 2, lty = 3, add = TRUE)
legend("bottomright", legend = c("1 year", "3 years", "5 years"),
       col = c("#2E9FDF", "#E74C3C", "#27AE60"), lty = 1:3, cex = 0.8)
dev.off()

# Load required library
library(ggplot2)

# Perform PCA on selected gene expression matrix
pca_res <- prcomp(selected_expression_matrix, scale. = TRUE)

# Create a data frame for PCA results
pca_data <- data.frame(
  PC1 = pca_res$x[, 1],
  PC2 = pca_res$x[, 2],
  RiskGroup = basal_clinical$risk_group
)

# Plot PCA using ggplot2
pdf("Basal_pca.pdf")
ggplot(pca_data, aes(x = PC1, y = PC2, color = RiskGroup)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(title = "PCA Plot of Patients", x = "PC1", y = "PC2", color = "Risk Group") +
  theme_minimal() +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C"))
dev.off()

library(Rtsne)

# Perform t-SNE
tsne_res <- Rtsne(as.matrix(selected_expression_matrix), dims = 2, perplexity = 30)

# Add results to clinical data
basal_clinical$tSNE1 <- tsne_res$Y[, 1]
basal_clinical$tSNE2 <- tsne_res$Y[, 2]

# Plot t-SNE
pdf("Basal_tsne.pdf")
ggplot(basal_clinical, aes(x = tSNE1, y = tSNE2, color = risk_group)) +
  geom_point(alpha = 0.8) +
  labs(x = "tSNE1", y = "tSNE2") +
  scale_color_manual(values = c("Low" = "#2E9FDF", "High" = "#E74C3C")) +
  theme_minimal()
dev.off()
