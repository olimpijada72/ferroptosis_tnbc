
  # PODEŠAVANJE RADNOG FOLDERA
  

# Putanja do foldera
output_dir <- "C:/Tatjana/Ferro Cupro Bioinformatika/Basal vs LumA"

# Ako folder ne postoji, napravi ga
if (!dir.exists(output_dir)) {
  dir.create(output_dir, recursive = TRUE)
}

# Postavi kao radni direktorijum
setwd(output_dir)

#  Instal

# INSTALACIJA PAKETA
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")

BiocManager::install("clusterProfiler")
BiocManager::install("org.Hs.eg.db")

# Učitaj biblioteku
library(openxlsx)
library(limma)

expr_raw <- read.xlsx("filtered_expression_data.xlsx")

# Pretpostavljamo da je prva kolona naziv gena
rownames(expr_raw) <- expr_raw[[1]]
filtered_expression_data <- expr_raw[, -1]  # uklanjamo prvu kolonu (gene names)

# UČITAVANJE PODATAKA
filtered_expression_data <- read.xlsx("filtered_expression_data.xlsx", rowNames = TRUE)
basal_clinical <- read.xlsx("basal_clinical_data.xlsx", sheet = 1)


# Extract expression matrix for High vs Low risk groups
dge_expression_data <- filtered_expression_data[, colnames(filtered_expression_data) %in% basal_clinical$patientId]

# Ensure sample order matches
risk_groups <- basal_clinical$risk_group
names(risk_groups) <- basal_clinical$patientId
risk_groups <- risk_groups[colnames(dge_expression_data)]

# Create design matrix
group <- factor(risk_groups, levels = c("Low", "High"))
design <- model.matrix(~ group)
colnames(design) <- c("Low", "HighvsLow")

# Fit linear model
fit <- lmFit(dge_expression_data, design)
fit <- eBayes(fit)

library(clusterProfiler)
library(org.Hs.eg.db)

gene_list <- fit$coefficients[, "HighvsLow"]
names(gene_list) <- rownames(fit$coefficients)
gene_list <- sort(gene_list, decreasing = TRUE)

# Convert gene symbols to ENTREZ IDs
gene_list_entrez <- bitr(names(gene_list), 
                         fromType="SYMBOL", 
                         toType="ENTREZID", 
                         OrgDb=org.Hs.eg.db)

gene_list <- gene_list[names(gene_list) %in% gene_list_entrez$SYMBOL]
names(gene_list) <- gene_list_entrez$ENTREZID[match(names(gene_list), gene_list_entrez$SYMBOL)]


# Run GSEA for GO terms
gsea_go <- gseGO(
  geneList = gene_list,
  OrgDb = org.Hs.eg.db,
  ont = "ALL",
  keyType = "ENTREZID",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05
)

# Save GSEA GO results
write.csv(as.data.frame(gsea_go), "Basal_GSEA_GO_High_vs_Low.csv")

#Run GSEA for KEGG pathways
gsea_kegg <- gseKEGG(
  geneList = gene_list,
  organism = "hsa",
  minGSSize = 10,
  maxGSSize = 500,
  pvalueCutoff = 0.05
)

# Save GSEA KEGG results
write.csv(as.data.frame(gsea_kegg), "Basal_GSEA_KEGG_High_vs_Low.csv")

# Dotplot for Top Gene Sets
pdf("Basal_GSEA_GO_dotplot.pdf")
dotplot(gsea_go, showCategory = 15)  # Shows top 10 enriched categories
dev.off()

# Dotplot for Top Gene Sets
pdf("Basal_GSEA_KEGG_dotplot.pdf")
dotplot(gsea_kegg, showCategory = 15)  # Shows top 10 enriched categories
dev.off()
