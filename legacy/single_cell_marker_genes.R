library(Seurat)
library(Matrix)

data_dir <- "~/Downloads/Wu_etal_2021_BRCA_scRNASeq 2"  
counts <- readMM(file.path(data_dir, "count_matrix_sparse.mtx"))
barcodes <- readLines(file.path(data_dir, "count_matrix_barcodes.tsv"))
genes <- read.delim(file.path(data_dir, "count_matrix_genes.tsv"), header = FALSE)

# Proveri dimenzije
dim(counts)

# Kreiraj Seurat objekat
seurat_obj <- CreateSeuratObject(counts = counts)
colnames(seurat_obj) <- barcodes
rownames(seurat_obj) <- genes$V1

#Ucitaj metadatu
metadata <- read.csv(file.path(data_dir, "metadata.csv"), row.names = 1)

# Proveri da li se redovi metapodataka poklapaju sa kolonama (ćelijama)
if (all(rownames(metadata) %in% colnames(seurat_obj))) {
  seurat_obj <- AddMetaData(seurat_obj, metadata)
} else {
  stop("Metadata row names do not match cell barcodes!")
}

# Izdvoj samo TNBC semplove
seurat_tnbc <- subset(seurat_obj, subset = subtype == "TNBC")

seurat_tnbc <- NormalizeData(seurat_tnbc)  # Normalizacija podataka
seurat_tnbc <- FindVariableFeatures(seurat_tnbc)  # Pronalaženje varijabilnih gena
seurat_tnbc <- ScaleData(seurat_tnbc)  # Skaliranje podataka
seurat_tnbc <- RunPCA(seurat_tnbc)  # PCA analiza

# Dimenziona redukcija - UMAP i t-SNE
seurat_tnbc <- RunUMAP(seurat_tnbc, dims = 1:30)  # Proveri broj PC komponenti ako je potrebno
seurat_tnbc <- RunTSNE(seurat_tnbc, dims = 1:30)

saveRDS(seurat_tnbc, "GSE176078_seurat_TNBC.rds")

# Vizualizujemo klastere iz vec postojecih anotacija
pdf("Seurat_UMAP_major.pdf")
DimPlot(seurat_tnbc, group.by = "celltype_major", label = TRUE, repel = TRUE) + ggtitle("Major Cell Types")
dev.off()

pdf("Seurat_UMAP_minor.pdf", width = 12, height = 10)
DimPlot(seurat_tnbc, group.by = "celltype_minor", label = TRUE, repel = TRUE) + ggtitle("Minor Cell Types")
dev.off()

# Gene markers ID
Idents(seurat_tnbc) <- "celltype_major"  
markers <- FindAllMarkers(seurat_tnbc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
# Save markers to CSV file
write.csv(markers, "seurat_tnbc_markers_major.csv", row.names = FALSE)


my_genes <- selected_genes  # Unesi nazive svojih gena

pdf("major_selected_genes_plots.pdf", width = 12, height = 10)
FeaturePlot(seurat_tnbc, features = selected_genes, cols = c("lightgray", "blue"))
VlnPlot(seurat_tnbc, features = my_genes, group.by = "celltype_major", pt.size = 0.2)
DotPlot(seurat_tnbc, features = my_genes, group.by = "celltype_major") + RotatedAxis()
dev.off()

Idents(seurat_tnbc) <- "celltype_minor"  
markers <- FindAllMarkers(seurat_tnbc, only.pos = TRUE, min.pct = 0.25, logfc.threshold = 0.25)
head(markers)
# Save markers to CSV file
write.csv(markers, "seurat_tnbc_markers_minor.csv", row.names = FALSE)


pdf("minor_selected_genes_plots.pdf", width = 18, height = 16)
FeaturePlot(seurat_tnbc, features = selected_genes, cols = c("lightgray", "blue"))
DotPlot(seurat_tnbc, features = my_genes, group.by = "celltype_minor") + RotatedAxis()
dev.off()

pdf("minor_selected_genes_violin_plot.pdf", width = 26, height = 22)
VlnPlot(seurat_tnbc, features = my_genes, group.by = "celltype_minor", pt.size = 0.2)
dev.off()

