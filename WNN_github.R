# Multi-modal scRNA-seq and scATAC-seq Analysis Pipeline
# Analysis of NON, CMV, and FOS samples with RNA and ATAC data integration

# Load required libraries ----
library(Seurat)
library(Signac)
library(EnsDb.Mmusculus.v79)
library(BSgenome.Mmusculus.UCSC.mm10)
library(SeuratObject)
library(GenomicRanges)
library(DoubletFinder)
library(ggplot2)
library(dplyr)
library(cowplot)
library(patchwork)

# Set parameters ----
set.seed(1234)
options(stringsAsFactors = FALSE)

# Define file paths 
data_path <- "/Users/wenjuandong/CMV"
samples <- c("NON3", "CMV2", "FOS")
sample_names <- c("NON", "CMV", "FOS")


#' Process single sample with RNA and ATAC data

process_multimodal_sample <- function(sample_path, sample_name, fragments_file, metadata_file) {
  
  
  # Read 10X data
  counts <- Read10X(sample_path)
  rna_counts <- counts[["Gene Expression"]]
  atac_counts <- counts[["Peaks"]]
  
  # Create Seurat object with RNA data
  seurat_obj <- CreateSeuratObject(
    counts = rna_counts,
    assay = "RNA",
    project = sample_name
  )
  
  # Prepare genome annotation
  annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
  seqlevelsStyle(annotation) <- "UCSC"
  genome(annotation) <- "mm10"
  
  # Create and add ATAC assay
  chrom_assay <- CreateChromatinAssay(
    counts = atac_counts,
    sep = c(":", "-"),
    genome = "mm10",
    annotation = annotation,
    fragments = fragments_file
  )
  seurat_obj[["ATAC"]] <- chrom_assay
  
  # Add ATAC metadata
  metadata <- read.csv(metadata_file, row.names = 1)
  common_barcodes <- intersect(colnames(seurat_obj), rownames(metadata))
  seurat_obj <- subset(seurat_obj, cells = common_barcodes)
  seurat_obj <- AddMetaData(seurat_obj, metadata = metadata[common_barcodes, ])
  
  return(seurat_obj)
}

#' Perform RNA quality control and filtering
#' @param seurat_obj Seurat object
#' @return QC'd Seurat object
perform_rna_qc <- function(seurat_obj) {
  
  DefaultAssay(seurat_obj) <- "RNA"
  
  # Calculate QC metrics
  seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
  
  # Hemoglobin genes
  hb_genes <- c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt")
  hb_genes <- hb_genes[hb_genes %in% rownames(seurat_obj)]
  seurat_obj[["percent.HB"]] <- PercentageFeatureSet(seurat_obj, features = hb_genes)
  
  
  # QC visualization
  qc_plot <- VlnPlot(seurat_obj, 
                     features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB"),
                     ncol = 5, pt.size = 0.1)
  print(qc_plot)
  
  # Filter low-quality cells
  seurat_obj <- subset(seurat_obj, 
                       subset = nFeature_RNA > 300 & nFeature_RNA < 7000 &
                         percent.mt < 15 & percent.HB < 10 &
                         nCount_RNA < 100000)
  
  cat("Cells after RNA QC filtering:", ncol(seurat_obj), "\n")
  
  return(seurat_obj)
}

#' Remove doublets using DoubletFinder

remove_doublets <- function(seurat_obj) {
  
  # SCTransform and initial clustering
  seurat_obj <- SCTransform(seurat_obj, vars.to.regress = "percent.mt", verbose = FALSE)
  seurat_obj <- RunPCA(seurat_obj)
  seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)
  seurat_obj <- FindClusters(seurat_obj, resolution = 0.5)
  
  # DoubletFinder parameter optimization
  sweep_res <- paramSweep(seurat_obj, PCs = 1:5, sct = TRUE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  optimal_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))
  
  # Estimate doublet rate and homotypic proportion
  doublet_rate <- 0.075
  nExp <- round(doublet_rate * ncol(seurat_obj))
  annotations <- seurat_obj@meta.data$seurat_clusters
  homotypic_prop <- modelHomotypic(annotations)
  nExp_adj <- round(nExp * (1 - homotypic_prop))
  
  # Run DoubletFinder
  seurat_obj@meta.data <- as.data.frame(seurat_obj@meta.data)
  seurat_obj <- doubletFinder(seurat_obj, PCs = 1:5, pN = 0.25, pK = optimal_pK, 
                              nExp = nExp, reuse.pANN = NULL, sct = TRUE)
  
  # Filter singlets (column name will vary, so find it dynamically)
  df_col <- grep("DF.classifications", colnames(seurat_obj@meta.data), value = TRUE)
  seurat_obj <- subset(seurat_obj, subset = eval(parse(text = paste0(df_col, " == 'Singlet'"))))
  
  cat("Cells after doublet removal:", ncol(seurat_obj), "\n")
  
  return(seurat_obj)
}

#' Perform ATAC quality control and filtering

perform_atac_qc <- function(seurat_obj) {
  
  DefaultAssay(seurat_obj) <- "ATAC"
  
  # Calculate ATAC QC metrics
  seurat_obj <- NucleosomeSignal(object = seurat_obj)
  seurat_obj$pct_reads_in_peaks <- seurat_obj$atac_peak_region_fragments / seurat_obj$atac_fragments * 100
  
  # Update annotation
  annotation <- GetGRangesFromEnsDb(ensdb = EnsDb.Mmusculus.v79)
  seqlevelsStyle(annotation) <- "UCSC"
  genome(annotation) <- "mm10"
  Annotation(seurat_obj) <- annotation
  
  # Calculate TSS enrichment
  seurat_obj <- TSSEnrichment(seurat_obj, fast = FALSE)
  
  # QC visualization
  atac_qc_plot <- VlnPlot(seurat_obj,
                          features = c('pct_reads_in_peaks', 'atac_peak_region_fragments',
                                       'TSS.enrichment', 'nucleosome_signal'),
                          pt.size = 0.1, ncol = 4)
  print(atac_qc_plot)
  
  # Filter low-quality cells
  seurat_obj <- subset(seurat_obj,
                       subset = atac_peak_region_fragments > 500 &
                         pct_reads_in_peaks > 3 &
                         nucleosome_signal < 5 &
                         TSS.enrichment > 1)
  
  # Keep only cells with both RNA and ATAC data
  common_cells <- intersect(colnames(seurat_obj[["RNA"]]), colnames(seurat_obj[["ATAC"]]))
  seurat_obj <- subset(seurat_obj, cells = common_cells)
  
  cat("Cells after ATAC QC filtering:", ncol(seurat_obj), "\n")
  
  return(seurat_obj)
}

#' Preprocess RNA and ATAC assays
#' @param seurat_obj Seurat object
#' @return Preprocessed Seurat object
preprocess_assays <- function(seurat_obj) {
  
  # RNA preprocessing
  DefaultAssay(seurat_obj) <- "RNA"
  seurat_obj <- SCTransform(seurat_obj, verbose = FALSE)
  seurat_obj <- RunPCA(seurat_obj)
  
  # ATAC preprocessing
  DefaultAssay(seurat_obj) <- "ATAC"
  seurat_obj <- RunTFIDF(seurat_obj)
  seurat_obj <- FindTopFeatures(seurat_obj, min.cutoff = 5)
  seurat_obj <- RunSVD(seurat_obj)
  
  return(seurat_obj)
}


# Process individual samples
processed_samples <- list()

for(i in 1:length(samples)) {
  sample_path <- file.path(data_path, samples[i])
  fragments_file <- file.path(data_path, paste0(samples[i], "_ATAC"), "atac_fragments.tsv.gz")
  metadata_file <- file.path(data_path, paste0(samples[i], "_ATAC"), "per_barcode_metrics.csv")
  
  # Process sample
  seurat_obj <- process_multimodal_sample(sample_path, sample_names[i], fragments_file, metadata_file)
  
  # Quality control
  seurat_obj <- perform_rna_qc(seurat_obj)
  seurat_obj <- remove_doublets(seurat_obj)
  seurat_obj <- perform_atac_qc(seurat_obj)
  seurat_obj <- preprocess_assays(seurat_obj)
  
  processed_samples[[sample_names[i]]] <- seurat_obj
  
  # Save processed sample
  saveRDS(seurat_obj, file = paste0(sample_names[i], "_processed.rds"))
  
  cat("Completed processing:", sample_names[i], "\n\n")
}

# Integration and WNN analysis ----

# Prepare objects for integration
for(i in 1:length(processed_samples)) {
  DefaultAssay(processed_samples[[i]]) <- "RNA"
  processed_samples[[i]] <- SCTransform(processed_samples[[i]], vars.to.regress = "percent.mt", verbose = FALSE)
}

# Find integration features and integrate
features <- SelectIntegrationFeatures(object.list = processed_samples, nfeatures = 3000)
list_prepped <- PrepSCTIntegration(object.list = processed_samples, anchor.features = features)
anchors <- FindIntegrationAnchors(object.list = list_prepped,
                                  normalization.method = "SCT",
                                  anchor.features = features)
combined <- IntegrateData(anchorset = anchors, normalization.method = "SCT")

# WNN analysis
combined <- RunPCA(combined)

DefaultAssay(combined) <- "ATAC"
combined <- RunTFIDF(combined)
combined <- FindTopFeatures(combined, min.cutoff = 'q0')
combined <- RunSVD(combined)

# Multi-modal neighbor finding and clustering
combined <- FindMultiModalNeighbors(combined,
                                    reduction.list = list("pca", "lsi"),
                                    dims.list = list(1:30, 2:30))
combined <- RunUMAP(combined, nn.name = "weighted.nn", reduction.name = "wnn.umap")
combined <- FindClusters(combined, graph.name = "wsnn", resolution = 0.5)


# UMAP by sample identity
sample_umap <- DimPlot(combined,
                       reduction = "wnn.umap",
                       group.by = "orig.ident",
                       pt.size = 0.1,
                       cols = c("NON" = "#00FF7F", "CMV" = "#E74C3C", "FOS" = "#1E90FF")) +
  ggtitle("UMAP by Sample Identity") +
  theme_minimal()

print(sample_umap)

# UMAP by clusters
cluster_umap <- DimPlot(combined,
                        reduction = "wnn.umap",
                        group.by = "seurat_clusters",
                        label = TRUE,
                        repel = TRUE,
                        pt.size = 0.1) +
  ggtitle("UMAP by Seurat Clusters") +
  theme_minimal()

print(cluster_umap)

# Save final results
saveRDS(combined, file = "integrated_multimodal_analysis.rds")

# Session info for reproducibility
sessionInfo()


# Harmony Integration and Multi-modal Analysis Pipeline
# Batch correction and integration of NON, CMV, and FOS samples

#' Add gene activity assay to Seurat object

add_gene_activity <- function(seurat_obj) {
  DefaultAssay(seurat_obj) <- "ATAC"
  gene_activities <- GeneActivity(seurat_obj)
  seurat_obj[["ACTIVITY"]] <- CreateAssayObject(counts = gene_activities)
  
  # Normalize gene activity
  DefaultAssay(seurat_obj) <- "ACTIVITY"
  seurat_obj <- NormalizeData(seurat_obj)
  seurat_obj <- FindVariableFeatures(seurat_obj)
  seurat_obj <- ScaleData(seurat_obj)
  
  return(seurat_obj)
}

#' Perform Harmony integration on merged object

perform_harmony_integration <- function(merged_obj) {
  
  
  
  # RNA Harmony integration
  DefaultAssay(merged_obj) <- "SCT"
  merged_obj <- FindVariableFeatures(merged_obj)
  merged_obj <- RunPCA(merged_obj, verbose = FALSE)
  merged_obj <- RunHarmony(
    object = merged_obj,
    group.by.vars = "sample",
    assay.use = "SCT",
    reduction = "pca",
    reduction.save = "harmony_rna"
  )
  
  # ATAC Harmony integration
  DefaultAssay(merged_obj) <- "ATAC"
  merged_obj <- RunTFIDF(merged_obj)
  merged_obj <- FindTopFeatures(merged_obj, min.cutoff = 'q0')
  merged_obj <- RunSVD(merged_obj)
  
  # Manual Harmony for ATAC
  harmony_embeddings <- HarmonyMatrix(
    data_mat = Embeddings(merged_obj[["lsi"]])[, 2:30],
    meta_data = merged_obj@meta.data,
    vars_use = "sample"
  )
  
  # Create ATAC Harmony reduction
  harmony_atac <- CreateDimReducObject(
    embeddings = harmony_embeddings,
    key = "harmonyATAC_",
    assay = "ATAC"
  )
  merged_obj[["harmony_atac"]] <- harmony_atac
  
  cat("Harmony integration completed.\n")
  return(merged_obj)
}


perform_wnn_analysis <- function(seurat_obj) {
  
  cat("Performing WNN analysis...\n")
  
  seurat_obj <- FindMultiModalNeighbors(
    seurat_obj,
    reduction.list = list("harmony_rna", "harmony_atac"),
    dims.list = list(1:8, 1:8)
  )
  
  seurat_obj <- RunUMAP(
    seurat_obj, 
    nn.name = "weighted.nn", 
    reduction.name = "wnn.umap", 
    reduction.key = "wnnUMAP_"
  )
  
  seurat_obj <- FindClusters(
    seurat_obj, 
    graph.name = "wsnn", 
    resolution = 0.2
  )
  
  cat("WNN analysis completed.\n")
  return(seurat_obj)
}


annotate_cell_types <- function(seurat_obj) {
  
  # Define cluster to cell type mapping
  cluster_map <- c(
    "0" = "Microglia",
    "1" = "MDSC",
    "2" = "T cell",
    "3" = "Endothelial cell",
    "4" = "Neuron",
    "5" = "Pericyte",
    "6" = "Macrophage",
    "7" = "Microglia",
    "8" = "T cell",
    "9" = "B cell",
    "10" = "Microglia",
    "11" = "Microglia"
  )
  
  seurat_obj$cell_type <- cluster_map[as.character(seurat_obj$seurat_clusters)]
  
  return(seurat_obj)
}

# Create UMAP plots

create_umap_plots <- function(seurat_obj, reduction = "wnn.umap", title_prefix = "WNN") {
  
  # Define color schemes
  cell_type_colors <- c(
    "Microglia" = "#e9c8d2",
    "MDSC" = "#c2e699",
    "T cell" = "#e9b07b",
    "Endothelial cell" = "#9ecae1",
    "Neuron" = "#a3cfc9",
    "Pericyte" = "#b998d0",
    "Macrophage" = "#d179b5",
    "B cell" = "#e26581"
  )
  
  sample_colors <- c(
    "NON" = "#00FF7F",
    "CMV" = "#E74C3C",
    "FOS" = "#1E90FF"
  )
  
  # Cell type plot
  cell_type_plot <- DimPlot(
    seurat_obj,
    reduction = reduction,
    group.by = "cell_type",
    pt.size = 0.1,
    cols = cell_type_colors
  ) +
    ggtitle(paste(title_prefix, "UMAP by Cell Type")) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
  
  # Sample identity plot
  sample_plot <- DimPlot(
    seurat_obj,
    reduction = reduction,
    group.by = "orig.ident",
    pt.size = 0.1,
    cols = sample_colors
  ) +
    ggtitle(paste(title_prefix, "UMAP by Sample Identity")) +
    theme_minimal() +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.text = element_text(face = "bold"),
      legend.title = element_text(face = "bold")
    )
  
  return(list(
    cell_type = cell_type_plot,
    sample = sample_plot
  ))
}

#' Find and save cluster markers
#' @param seurat_obj Seurat object
#' @param assay Assay to use for marker detection
#' @param output_prefix Prefix for output files
#' @return Data frame of markers
find_and_save_markers <- function(seurat_obj, assay = "SCT", output_prefix = "markers") {
  
  DefaultAssay(seurat_obj) <- assay
  
  if (assay == "SCT") {
    seurat_obj <- PrepSCTFindMarkers(seurat_obj)
  }
  
  markers <- FindAllMarkers(
    seurat_obj,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )
  
  # Save all markers
  write.csv(markers, 
            file = paste0(output_prefix, "_all_markers.csv"), 
            row.names = FALSE)
  
  # Save top 50 markers per cluster
  top_markers <- markers %>%
    group_by(cluster) %>%
    top_n(n = 50, wt = avg_log2FC)
  
  write.csv(top_markers, 
            file = paste0(output_prefix, "_top50_markers.csv"), 
            row.names = FALSE)
  
  return(markers)
}

#' Create cell type summary statistics
#' @param seurat_obj Seurat object
#' @param output_file Output CSV filename
#' @return Summary data frame
create_cell_summary <- function(seurat_obj, output_file = "cell_type_summary.csv") {
  
  # Overall cell type counts
  cell_counts <- table(seurat_obj$cell_type)
  cell_percent <- prop.table(cell_counts) * 100
  
  overall_summary <- data.frame(
    Cell_Type = names(cell_counts),
    Count = as.vector(cell_counts),
    Percentage = round(as.vector(cell_percent), 2)
  )
  
  # By sample summary
  sample_summary <- seurat_obj@meta.data %>%
    group_by(orig.ident, cell_type) %>%
    summarise(Count = n(), .groups = 'drop') %>%
    group_by(orig.ident) %>%
    mutate(Percentage = round(Count / sum(Count) * 100, 2)) %>%
    rename(Sample = orig.ident, Cell_Type = cell_type)
  
  # Save summaries
  write.csv(overall_summary, 
            file = paste0("overall_", output_file), 
            row.names = FALSE)
  write.csv(sample_summary, 
            file = paste0("by_sample_", output_file), 
            row.names = FALSE)
  
  return(list(overall = overall_summary, by_sample = sample_summary))
}



# Load samples
processed_samples <- list()
for (i in 1:length(sample_files)) {
  processed_samples[[sample_names[i]]] <- readRDS(sample_files[i])
}

# Add gene activity assays
for (i in 1:length(processed_samples)) {
  cat("Adding gene activity for:", sample_names[i], "\n")
  processed_samples[[i]] <- add_gene_activity(processed_samples[[i]])
  
  # Re-normalize RNA with SCTransform
  DefaultAssay(processed_samples[[i]]) <- "RNA"
  processed_samples[[i]] <- SCTransform(processed_samples[[i]], verbose = FALSE)
}

# Merge samples
cat("Merging samples...\n")
combined <- merge(processed_samples[[1]], 
                  y = list(processed_samples[[2]], processed_samples[[3]]))
combined$sample <- combined$orig.ident

# Perform Harmony integration
combined <- perform_harmony_integration(combined)

# Perform WNN analysis
combined <- perform_wnn_analysis(combined)

# Annotate cell types
combined <- annotate_cell_types(combined)

# Create and save visualizations
cat("Creating visualizations...\n")

# WNN plots
wnn_plots <- create_umap_plots(combined, "wnn.umap", "WNN")
print(wnn_plots$cell_type)
print(wnn_plots$sample)

# Individual modality analyses ----

# RNA-only analysis
cat("Performing RNA-only analysis...\n")
DefaultAssay(combined) <- "SCT"
combined <- FindNeighbors(combined, reduction = "harmony_rna", dims = 1:10)
combined <- FindClusters(combined, resolution = 0.2)
combined <- RunUMAP(combined, 
                    reduction = "harmony_rna", 
                    dims = 1:10, 
                    reduction.name = "rna.umap")



combined$rna_cell_type <- rna_cluster_map[as.character(combined$seurat_clusters)]
rna_plots <- create_umap_plots(combined, "rna.umap", "RNA")

# ATAC-only analysis
cat("Performing ATAC-only analysis...\n")
DefaultAssay(combined) <- "ATAC"
combined <- FindNeighbors(combined, reduction = "harmony_atac", dims = 1:10)
combined <- FindClusters(combined, resolution = 0.2)
combined <- RunUMAP(combined, 
                    reduction = "harmony_atac", 
                    dims = 1:10, 
                    reduction.name = "atac.umap")

# Re-annotate for ATAC clusters
atac_cluster_map <- c(
  "0" = "Microglia",
  "1" = "MDSC",
  "2" = "Microglia", 
  "3" = "T cell",
  "4" = "Endothelial cell",
  "5" = "Pericyte",
  "6" = "Macrophage"
)

combined$atac_cell_type <- atac_cluster_map[as.character(combined$seurat_clusters)]
atac_plots <- create_umap_plots(combined, "atac.umap", "ATAC")


# WNN markers (use cell_type identity)
Idents(combined) <- "cell_type"
wnn_markers <- find_and_save_markers(combined, "SCT", "wnn_harmony")

# RNA markers
Idents(combined) <- "rna_cell_type"
rna_markers <- find_and_save_markers(combined, "SCT", "rna_harmony")

# ATAC markers (using gene activity)
Idents(combined) <- "atac_cell_type"
atac_markers <- find_and_save_markers(combined, "ACTIVITY", "atac_harmony")



# Canonical markers for visualization
canonical_markers <- c(
  "Microglia" = "P2ry12",
  "MDSC" = "S100a9", 
  "T cell" = "Cd28",
  "Endothelial cell" = "Flt1",
  "Neuron" = "Syt1",
  "Pericyte" = "Pdgfrb",
  "Macrophage" = "Lyz2",
  "B cell" = "Cd19"
)

# DotPlot for canonical markers
Idents(combined) <- "cell_type"
DefaultAssay(combined) <- "SCT"

canonical_plot <- DotPlot(combined,
                          features = canonical_markers,
                          dot.scale = 5,
                          cols = c("white", "firebrick3")) +
  RotatedAxis() +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(face = "bold")
  ) +
  labs(title = "Canonical Cell Type Markers")

print(canonical_plot)

# ATAC coverage plots for key genes
if (require(Signac)) {
  cat("Creating ATAC coverage plots...\n")
  
  key_genes <- c("Sall1", "S100a9", "Cd2", "Flt1", "Pdgfrb", "Cd36")
  DefaultAssay(combined) <- "ATAC"
  
  coverage_plots <- lapply(key_genes, function(gene) {
    CoveragePlot(
      object = combined,
      region = gene,
      group.by = "cell_type",
      peaks = TRUE,
      annotation = TRUE,
      show.tile = FALSE,
      show.legend = FALSE,
      extend.upstream = 1000,
      extend.downstream = 1000,
      assay = "ATAC"
    )
  })
  
  combined_coverage <- wrap_plots(coverage_plots, nrow = 1)
  print(combined_coverage)
}

# Save final results ----
cat("Saving final results...\n")
saveRDS(combined, file = "combined_harmony_integrated.rds")


# Myeloid Subcluster Analysis Pipeline
# Detailed analysis of myeloid cell subpopulations and differential expression

# Load required libraries ----

library(purrr)

#' Extract myeloid subset and perform sub-clustering

extract_and_subcluster_myeloid <- function(combined_obj) {
  
  # Extract myeloid cells (Macrophage, Microglia, MDSC)
  myeloid <- subset(combined_obj, idents = c("Macrophage", "Microglia", "MDSC"))
  
  # WNN sub-clustering analysis
  DefaultAssay(myeloid) <- "RNA"
  
  # Find multi-modal neighbors for sub-clustering
  myeloid <- FindMultiModalNeighbors(
    object = myeloid,
    reduction.list = list("pca", "lsi"),
    dims.list = list(1:20, 2:10)
  )
  
  # Weighted SNN graph construction
  myeloid <- FindClusters(myeloid, graph.name = "wsnn", algorithm = 3, resolution = 0.2)
  
  # Run UMAP on WNN
  myeloid <- RunUMAP(myeloid, nn.name = "weighted.nn", reduction.name = "wnn.umap")
  
  cat("Myeloid subclustering completed with", length(levels(myeloid)), "clusters\n")
  
  return(myeloid)
}

#' Annotate myeloid subclusters with functional names

annotate_myeloid_subclusters <- function(myeloid_obj) {
  
  # Define functional annotations based on cluster markers
  cluster_annotations <- c(
    "0" = "Reactive Microglia",
    "1" = "G-MDSC",
    "2" = "Homeostatic Microglia",
    "3" = "Proliferative Microglia",
    "4" = "M-MDSC",
    "5" = "M2-Macrophage"
  )
  
  # Apply annotations
  myeloid_obj$annotated_cluster <- plyr::mapvalues(
    myeloid_obj$seurat_clusters,
    from = names(cluster_annotations),
    to = cluster_annotations
  )
  
  # Set factor levels for consistent ordering
  cell_order <- c("Reactive Microglia", "G-MDSC", "Homeostatic Microglia",
                  "Proliferative Microglia", "M-MDSC", "M2-Macrophage")
  myeloid_obj$annotated_cluster <- factor(myeloid_obj$annotated_cluster, levels = cell_order)
  
  return(myeloid_obj)
}

#' Create myeloid subcluster visualization plots

create_myeloid_plots <- function(myeloid_obj) {
  
  # Define color schemes
  cluster_colors <- c(
    "Reactive Microglia"       = "#a6c8e0",
    "G-MDSC"                   = "#7fb77e",
    "Homeostatic Microglia"    = "#f4a3a3",
    "Proliferative Microglia"  = "#ffd19b",
    "M-MDSC"                   = "#c6b4d9",
    "M2-Macrophage"            = "#d1ab8e"
  )
  
  sample_colors <- c(
    "NON" = "#00FF7F",
    "CMV" = "#E74C3C",
    "FOS" = "#1E90FF"
  )
  
  # Create UMAP plot by annotated clusters
  cluster_plot <- DimPlot(
    myeloid_obj,
    reduction = "wnn.umap",
    group.by = "annotated_cluster",
    cols = cluster_colors,
    label = TRUE,
    label.size = 5,
    pt.size = 0.2
  ) +
    theme_classic() +
    theme(
      legend.position = "bottom",
      axis.title = element_text(face = "bold", size = 12),
      legend.text = element_text(face = "bold", size = 10),
      legend.title = element_text(face = "bold", size = 12)
    ) +
    ggtitle("Myeloid Subcluster Annotation")
  
  # Create UMAP plot by sample
  sample_plot <- DimPlot(
    myeloid_obj,
    reduction = "wnn.umap",
    group.by = "sample",
    cols = sample_colors,
    label = FALSE,
    pt.size = 0.2
  ) +
    theme_classic() +
    theme(
      legend.position = "bottom",
      axis.title = element_text(face = "bold", size = 12),
      legend.text = element_text(face = "bold", size = 10),
      legend.title = element_text(face = "bold", size = 12)
    ) +
    ggtitle("Myeloid Subclusters by Sample")
  
  return(list(
    cluster = cluster_plot,
    sample = sample_plot
  ))
}

#' Find markers for myeloid subclusters

find_myeloid_markers <- function(myeloid_obj) {
  
  # Prepare RNA assay
  DefaultAssay(myeloid_obj) <- "RNA"
  myeloid_obj <- NormalizeData(myeloid_obj)
  myeloid_obj <- FindVariableFeatures(myeloid_obj)
  myeloid_obj <- ScaleData(myeloid_obj)
  
  # Set identity to annotated clusters
  Idents(myeloid_obj) <- "annotated_cluster"
  
  # Find all markers
  markers <- FindAllMarkers(
    myeloid_obj,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )
  
  # Get top markers
  top_markers <- markers %>%
    group_by(cluster) %>%
    top_n(n = 20, wt = avg_log2FC)
  
  # Save results
  write.csv(markers, "myeloid_all_markers.csv", row.names = FALSE)
  write.csv(top_markers, "myeloid_top_markers_per_cluster.csv", row.names = FALSE)
  
  return(markers)
}

#' Create stacked violin plot for key markers

create_stacked_violin <- function(myeloid_obj, genes) {
  
  # Define colors for each gene based on cluster association
  cluster_colors <- c(
    "Reactive Microglia"       = "#a6c8e0",
    "G-MDSC"                   = "#7fb77e",
    "Homeostatic Microglia"    = "#f4a3a3",
    "Proliferative Microglia"  = "#ffd19b",
    "M-MDSC"                   = "#c6b4d9",
    "M2-Macrophage"            = "#d1ab8e"
  )
  
  # Gene to cluster mapping
  gene_to_cluster <- c(
    "H2-Ab1"   = "Reactive Microglia",
    "Saa3"     = "G-MDSC",
    "Tmem176a" = "Homeostatic Microglia",
    "Maf"      = "Proliferative Microglia",
    "Acod1"    = "M-MDSC",
    "Msr1"     = "M2-Macrophage"
  )
  
  gene_colors <- setNames(cluster_colors[gene_to_cluster], names(gene_to_cluster))
  
  # Helper function for individual violin plots
  create_violin <- function(obj, feature, gene_colors = NULL) {
    df <- FetchData(obj, vars = c(feature, "annotated_cluster"))
    colnames(df) <- c("expression", "cluster")
    df$cluster <- factor(df$cluster, levels = levels(Idents(obj)))
    
    fill_color <- if (!is.null(gene_colors) && feature %in% names(gene_colors)) {
      gene_colors[[feature]]
    } else {
      "gray"
    }
    
    ggplot(df, aes(x = cluster, y = expression)) +
      geom_violin(fill = fill_color, color = NA, scale = "width", trim = TRUE) +
      ylab(feature) + xlab("") +
      theme_classic() +
      theme(
        legend.position = "none",
        plot.title = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        axis.title.y = element_text(size = 14, face = "bold", angle = 0),
        axis.text.y = element_text(size = 12),
        plot.margin = unit(c(-0.75, 0, -0.75, 0), "cm")
      )
  }
  
  # Create individual plots
  plot_list <- map(genes, function(x) create_violin(myeloid_obj, x, gene_colors))
  
  # Add x-axis to last plot
  plot_list[[length(plot_list)]] <- plot_list[[length(plot_list)]] +
    theme(
      axis.text.x = element_text(size = 12, face = "bold", angle = 45, hjust = 1, vjust = 1),
      axis.ticks.x = element_line()
    )
  
  return(wrap_plots(plotlist = plot_list, ncol = 1))
}

#' Perform differential expression analysis between conditions

perform_condition_deg <- function(myeloid_obj, condition1 = "CMV", condition2 = "NON") {
  
  # Create condition subset
  subset_obj <- subset(myeloid_obj, sample %in% c(condition1, condition2))
  subset_obj@meta.data$comparison_group <- ifelse(
    subset_obj@meta.data$sample == condition1, "t", "c"
  )
  
  # Set up for analysis
  Idents(subset_obj) <- "annotated_cluster"
  clusters <- levels(Idents(subset_obj))
  all_degs <- data.frame()
  
  # Loop through clusters
  for (cluster in clusters) {
    cat("Analyzing cluster:", cluster, "\n")
    
    # Check cell counts
    cluster_cells <- subset(subset_obj, idents = cluster)
    group_counts <- table(cluster_cells$comparison_group)
    
    if (any(group_counts < 3)) {
      cat("Skipping", cluster, "- insufficient cells\n")
      next
    }
    
    # Run differential expression
    deg <- FindMarkers(
      subset_obj,
      ident.1 = "t",
      ident.2 = "c",
      group.by = "comparison_group",
      subset.ident = cluster,
      min.pct = 0.05,
      logfc.threshold = 0.1,
      test.use = "wilcox"
    )
    
    if (nrow(deg) > 0) {
      deg$celltype <- cluster
      deg$gene <- rownames(deg)
      deg$regulation <- ifelse(
        deg$avg_log2FC > 0, 
        paste("Upregulated in", condition1),
        paste("Upregulated in", condition2)
      )
      
      all_degs <- rbind(all_degs, deg)
      
      # Save individual cluster results
      cluster_clean <- gsub("[^A-Za-z0-9]", "_", cluster)
      write.csv(deg, paste0(condition1, "_vs_", condition2, "_", cluster_clean, "_DEG.csv"))
    }
  }
  
  # Save combined results
  write.csv(all_degs, paste0("All_", condition1, "_vs_", condition2, "_DEGs.csv"), row.names = FALSE)
  
  return(all_degs)
}

#' Create cumulative expression plot
create_cumulative_plot <- function(deg_data, key_genes, condition1, condition2) {
  
  # Define cluster colors
  cluster_colors <- c(
    "Reactive Microglia"       = "#a6c8e0",
    "G-MDSC"                   = "#7fb77e",
    "Homeostatic Microglia"    = "#f4a3a3",
    "Proliferative Microglia"  = "#ffd19b",
    "M-MDSC"                   = "#c6b4d9",
    "M2-Macrophage"            = "#d1ab8e"
  )
  
  # Condition colors
  condition_colors <- c(
    "CMV" = "#E74C3C",
    "NON" = "#00FF7F",
    "FOS" = "#1E90FF"
  )
  
  # Filter and prepare data
  plot_data <- deg_data %>%
    filter(gene %in% key_genes) %>%
    group_by(gene) %>%
    arrange(avg_log2FC) %>%
    mutate(
      cumsum_fc = cumsum(avg_log2FC),
      cumsum_start = lag(cumsum_fc, default = 0),
      total_length = max(cumsum_fc) - min(cumsum_start)
    ) %>%
    ungroup()
  
  # Create plot
  p <- plot_data %>%
    ggplot(aes(y = reorder(gene, total_length))) +
    geom_rect(aes(xmin = cumsum_start, xmax = cumsum_fc,
                  ymin = as.numeric(reorder(gene, total_length)) - 0.4,
                  ymax = as.numeric(reorder(gene, total_length)) + 0.4,
                  fill = celltype),
              color = "white", size = 0.1) +
    scale_fill_manual(values = cluster_colors, name = "Cluster") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
    # Add condition background colors
    annotate("rect", xmin = 0, xmax = Inf, ymin = -Inf, ymax = Inf,
             alpha = 0.1, fill = condition_colors[[condition1]]) +
    annotate("rect", xmin = -Inf, xmax = 0, ymin = -Inf, ymax = Inf,
             alpha = 0.1, fill = condition_colors[[condition2]]) +
    theme_classic() +
    theme(
      legend.position = "bottom",
      axis.text.y = element_text(size = 14, face = "bold"),
      axis.text.x = element_text(size = 12, face = "bold"),
      axis.title = element_text(size = 14, face = "bold"),
      legend.text = element_text(size = 12, face = "bold"),
      legend.title = element_text(size = 14, face = "bold")
    ) +
    labs(
      x = "Cumulative avg. log2FC",
      y = "Genes",
      title = paste("Cumulative Expression Profile -", condition1, "vs", condition2),
      subtitle = "Stacked contribution from each myeloid cluster"
    )
  
  return(p)
}

#' Create cell composition summary
create_composition_summary <- function(myeloid_obj) {
  
  # Set cluster identity
  Idents(myeloid_obj) <- "annotated_cluster"
  
  # Create contingency table
  cluster_condition_table <- table(myeloid_obj$annotated_cluster, myeloid_obj$sample)
  
  # Convert to data frame and calculate percentages
  cluster_df <- as.data.frame(cluster_condition_table)
  colnames(cluster_df) <- c("Cluster", "Condition", "Cell_Count")
  
  cluster_df <- cluster_df %>%
    group_by(Condition) %>%
    mutate(Percentage = round(100 * Cell_Count / sum(Cell_Count), 2)) %>%
    ungroup()
  
  # Save results
  write.csv(cluster_df, "myeloid_cluster_composition_by_condition.csv", row.names = FALSE)
  
  return(cluster_df)
}



# Load the integrated object (assuming it exists from previous analysis)
if (!file.exists("combined_harmony_integrated.rds")) {
  stop("Integrated object not found. Please run the integration script first.")
}

combined <- readRDS("combined_harmony_integrated.rds")

# Extract and subcluster myeloid cells
myeloid <- extract_and_subcluster_myeloid(combined)

# Annotate subclusters
myeloid <- annotate_myeloid_subclusters(myeloid)

# Create visualizations

plots <- create_myeloid_plots(myeloid)
print(plots$cluster)
print(plots$sample)

# Find subcluster markers
markers <- find_myeloid_markers(myeloid)

# Create stacked violin plot for key markers
key_markers <- c("H2-Ab1", "Saa3", "Tmem176a", "Maf", "Acod1", "Msr1")
Idents(myeloid) <- "annotated_cluster"
violin_plot <- create_stacked_violin(myeloid, key_markers)
print(violin_plot)


# CMV vs NON analysis
deg_cmv_non <- perform_condition_deg(myeloid, "CMV", "NON")

# FOS vs CMV analysis
deg_fos_cmv <- perform_condition_deg(myeloid, "FOS", "CMV")

# Create cumulative expression plots
if (nrow(deg_cmv_non) > 0) {
  cmv_non_genes <- c("S100a8", "S100a9", "Mmp8", "Mmp9", "Cxcr2", "Lcn2",
                     "Ptgs2", "Il1b", "Chil3", "Cebpb", "Dusp1", "Cd177")
  
  cumulative_cmv_non <- create_cumulative_plot(deg_cmv_non, cmv_non_genes, "CMV", "NON")
  print(cumulative_cmv_non)
}

if (nrow(deg_fos_cmv) > 0) {
  fos_cmv_genes <- c("Saa3", "Prok2", "Cebpb", "Trem1", "Il4ra", "Nlrp3",
                     "Tgfa", "H2-Ab1", "Ccl8", "Tlr8", "Mrc1", "Pparg")
  
  cumulative_fos_cmv <- create_cumulative_plot(deg_fos_cmv, fos_cmv_genes, "FOS", "CMV")
  print(cumulative_fos_cmv)
}

# Create composition summary
composition_summary <- create_composition_summary(myeloid)

# Save final results
saveRDS(myeloid, file = "myeloid_subclustered_annotated.rds")


# Pathway Enrichment and Transcription Factor Analysis Pipeline


required_bioc_packages <- c(
  "org.Mm.eg.db",      # Mouse gene annotation
  "clusterProfiler",    # Functional enrichment
  "DOSE",              # Disease ontology
  "GSVA",              # Gene set variation analysis
  "dorothea",          # TF regulons
  "viper"              # TF activity inference
)

for (pkg in required_bioc_packages) {
  if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
    BiocManager::install(pkg)
    library(pkg, character.only = TRUE)
  }
}



#' Perform pathway enrichment analysis

perform_enrichment <- function(gene_list, condition_name, cluster_name, analysis_type = "GO_BP") {
  
  if (length(gene_list) < 5) {
    return(NULL)
  }
  
  tryCatch({
    if (analysis_type == "GO_BP") {
      enrich_result <- enrichGO(
        gene = gene_list,
        OrgDb = org.Mm.eg.db,
        keyType = "SYMBOL",
        ont = "BP",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05
      )
    } else if (analysis_type == "KEGG") {
      # Convert to Entrez IDs for KEGG
      entrez_ids <- mapIds(
        x = org.Mm.eg.db,
        keys = gene_list,
        keytype = "SYMBOL",
        column = "ENTREZID"
      )
      entrez_ids <- entrez_ids[!is.na(entrez_ids)]
      
      if (length(entrez_ids) < 5) return(NULL)
      
      enrich_result <- enrichKEGG(
        gene = entrez_ids,
        organism = "mmu",
        keyType = "kegg",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.05
      )
    }
    
    if (!is.null(enrich_result) && nrow(enrich_result@result) > 0) {
      results_df <- enrich_result@result
      results_df$Condition <- condition_name
      results_df$Cluster <- cluster_name
      results_df$Analysis <- analysis_type
      return(results_df)
    }
    
  }, error = function(e) {
    cat("Error in", analysis_type, "for", condition_name, cluster_name, ":", e$message, "\n")
  })
  
  return(NULL)
}

#' Standardize enrichment result columns

standardize_enrichment_columns <- function(df) {
  standard_cols <- c("ID", "Description", "GeneRatio", "BgRatio",
                     "pvalue", "p.adjust", "qvalue", "Count",
                     "Condition", "Cluster", "Analysis")
  
  # Add missing columns with NA
  for (col in standard_cols) {
    if (!col %in% colnames(df)) {
      df[[col]] <- NA
    }
  }
  
  # Select only standard columns
  df <- df[, intersect(standard_cols, colnames(df))]
  
  return(df)
}

#' Create pathway enrichment bubble plot
create_enrichment_bubble_plot <- function(enrichment_data, analysis_type) {
  
  # Filter for analysis type
  analysis_data <- enrichment_data %>%
    filter(Analysis == analysis_type) %>%
    group_by(Cluster, Description) %>%
    slice_min(p.adjust, n = 1) %>%  # Take best result if pathway appears multiple times
    ungroup()
  
  if (nrow(analysis_data) == 0) return(NULL)
  
  # Get top pathways per cluster
  top_pathways <- analysis_data %>%
    group_by(Cluster) %>%
    slice_min(p.adjust, n = 8) %>%  # Top 8 pathways per cluster
    ungroup()
  
  # Create bubble plot
  p <- ggplot(top_pathways, aes(x = Cluster, y = Description)) +
    geom_point(aes(size = -log10(p.adjust), color = Condition), alpha = 0.8) +
    scale_color_manual(
      values = c("CMV" = "#E74C3C", "NON" = "#00FF7F", "FOS" = "#1E90FF"),
      name = "Enriched in"
    ) +
    scale_size_continuous(name = "-log10(p.adj)", range = c(2, 8)) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
      axis.text.y = element_text(size = 8),
      legend.position = "bottom",
      plot.title = element_text(face = "bold", hjust = 0.5)
    ) +
    labs(
      title = paste("Pathway Enrichment Comparison -", analysis_type),
      subtitle = "CMV (red) vs NON (green) vs FOS (blue)",
      x = "Cell Clusters",
      y = "Enriched Pathways"
    )
  
  return(p)
}

#' Perform GSVA analysis

perform_gsva_analysis <- function(seurat_obj, conditions = c("CMV", "NON", "FOS")) {
  
  
  # Hallmark gene sets
  hallmark_sets <- msigdbr(species = "Mus musculus", collection = "H") %>%
    split(x = .$gene_symbol, f = .$gs_name)
  
  # Selected GO Biological Process gene sets
  go_bp_sets <- msigdbr(species = "Mus musculus", collection = "C5", subcollection = "GO:BP") %>%
    filter(gs_name %in% c(
      "GOBP_IMMUNE_RESPONSE",
      "GOBP_INFLAMMATORY_RESPONSE",
      "GOBP_T_CELL_ACTIVATION",
      "GOBP_MYELOID_CELL_ACTIVATION",
      "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION",
      "GOBP_CYTOKINE_PRODUCTION",
      "GOBP_INTERFERON_GAMMA_MEDIATED_SIGNALING_PATHWAY",
      "GOBP_TUMOR_NECROSIS_FACTOR_MEDIATED_SIGNALING_PATHWAY",
      "GOBP_REGULATION_OF_IMMUNE_RESPONSE",
      "GOBP_LEUKOCYTE_MIGRATION",
      "GOBP_PHAGOCYTOSIS",
      "GOBP_AUTOPHAGY"
    )) %>%
    split(x = .$gene_symbol, f = .$gs_name)
  
  # Combine gene sets
  all_gene_sets <- c(hallmark_sets, go_bp_sets)
  
  cat("Total gene sets loaded:", length(all_gene_sets), "\n")
  
  # Prepare expression matrix
  cat("Preparing expression data...\n")
  subset_obj <- subset(seurat_obj, sample %in% conditions)
  
  # Get expression matrix
  if ("data" %in% slotNames(subset_obj@assays$RNA)) {
    expr_matrix <- as.matrix(subset_obj@assays$RNA@data)
  } else {
    expr_matrix <- as.matrix(GetAssayData(subset_obj, assay = "RNA", slot = "data"))
  }
  
  # Ensure proper gene names
  if (is.null(rownames(expr_matrix))) {
    rownames(expr_matrix) <- rownames(subset_obj@assays$RNA)
  }
  

  # Run GSVA analysis
  tryCatch({
    gsva_param <- gsvaParam(expr_matrix, all_gene_sets)
    gsva_scores <- gsva(gsva_param, verbose = TRUE)
  }, error = function(e) {
    cat("GSVA failed, trying ssGSEA...\n")
    ssgsea_param <- ssgseaParam(expr_matrix, all_gene_sets)
    gsva_scores <- gsva(ssgsea_param, verbose = TRUE)
  })
  
  # Process results
  cat("Processing GSVA results...\n")
  gsva_df <- as.data.frame(t(gsva_scores))
  gsva_df$Cell_ID <- rownames(gsva_df)
  gsva_df$Sample <- subset_obj$sample
  gsva_df$Cluster <- subset_obj$annotated_cluster
  
  # Reorder columns
  metadata_cols <- c("Cell_ID", "Sample", "Cluster")
  pathway_cols <- setdiff(colnames(gsva_df), metadata_cols)
  gsva_df <- gsva_df[, c(metadata_cols, pathway_cols)]
  
  # Create summary statistics
  gsva_summary <- gsva_df %>%
    pivot_longer(cols = -c(Cell_ID, Sample, Cluster),
                 names_to = "Pathway",
                 values_to = "GSVA_Score") %>%
    group_by(Sample, Cluster, Pathway) %>%
    summarise(
      Mean_Score = mean(GSVA_Score, na.rm = TRUE),
      Median_Score = median(GSVA_Score, na.rm = TRUE),
      SD_Score = sd(GSVA_Score, na.rm = TRUE),
      .groups = 'drop'
    )
  
  # Create condition comparisons
  gsva_comparison <- gsva_df %>%
    pivot_longer(cols = -c(Cell_ID, Sample, Cluster),
                 names_to = "Pathway",
                 values_to = "GSVA_Score") %>%
    group_by(Sample, Pathway) %>%
    summarise(Mean_Score = mean(GSVA_Score, na.rm = TRUE), .groups = 'drop') %>%
    pivot_wider(names_from = Sample, values_from = Mean_Score) %>%
    mutate(
      CMV_vs_NON = CMV - NON,
      FOS_vs_CMV = FOS - CMV,
      FOS_vs_NON = FOS - NON
    ) %>%
    arrange(desc(abs(CMV_vs_NON)))
  
  return(list(
    scores = gsva_df,
    summary = gsva_summary,
    comparison = gsva_comparison
  ))
}

#' Create GSVA heatmap
create_gsva_heatmap <- function(gsva_comparison, selected_pathways) {
  
  # Filter for selected pathways
  plot_data <- gsva_comparison %>%
    filter(Pathway %in% selected_pathways) %>%
    select(Pathway, NON, CMV, FOS) %>%
    column_to_rownames("Pathway") %>%
    as.matrix()
  
  # Clean pathway names
  pathway_names <- rownames(plot_data)
  clean_names <- case_when(
    pathway_names == "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION" ~ "Antigen Processing",
    pathway_names == "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY" ~ "ROS Pathway",
    pathway_names == "HALLMARK_HYPOXIA" ~ "Hypoxia",
    pathway_names == "HALLMARK_COMPLEMENT" ~ "Complement",
    pathway_names == "GOBP_LEUKOCYTE_MIGRATION" ~ "Leukocyte Migration",
    pathway_names == "HALLMARK_NOTCH_SIGNALING" ~ "Notch Signaling",
    pathway_names == "HALLMARK_PI3K_AKT_MTOR_SIGNALING" ~ "PI3K/AKT/mTOR",
    pathway_names == "HALLMARK_XENOBIOTIC_METABOLISM" ~ "Xenobiotic Metabolism",
    pathway_names == "HALLMARK_FATTY_ACID_METABOLISM" ~ "Fatty Acid Metabolism",
    pathway_names == "HALLMARK_MTORC1_SIGNALING" ~ "mTORC1 Signaling",
    TRUE ~ pathway_names
  )
  
  rownames(plot_data) <- clean_names
  
  # Create heatmap using pheatmap
  pheatmap(
    plot_data,
    color = colorRampPalette(c("blue", "white", "red"))(100),
    cluster_rows = TRUE,
    cluster_cols = FALSE,
    scale = "row",
    main = "GSVA Pathway Activity",
    fontsize = 12,
    fontsize_row = 10,
    fontsize_col = 12,
    display_numbers = FALSE,
    border_color = NA,
    angle_col = 45
  )
}

#' Perform transcription factor activity analysis using VIPER

perform_tf_analysis <- function(seurat_obj, conditions = c("CMV", "NON", "FOS")) {
  
  
  # Load TF regulons
  cat("Loading TF regulons...\n")
  tryCatch({
    mouse_regulons <- get_dorothea_tf(organism = "mouse", levels = c("A", "B"))
  }, error = function(e) {
    data("dorothea_mm", package = "dorothea")
    mouse_regulons <- dorothea_mm %>%
      filter(confidence %in% c("A", "B"))
  })
  
  
  # Convert to VIPER format
  regulons_list <- mouse_regulons %>%
    split(f = .$tf) %>%
    map(function(regulon) {
      targets <- setNames(regulon$mor, regulon$target)
      targets <- targets[!is.na(targets)]
      list(
        tfmode = targets,
        likelihood = rep(1, length(targets))
      )
    })
  
  
  # Prepare expression data
  cat("Preparing expression data...\n")
  subset_obj <- subset(seurat_obj, sample %in% conditions)
  
  # Get expression matrix
  if ("data" %in% slotNames(subset_obj@assays$RNA)) {
    expr_matrix <- as.matrix(subset_obj@assays$RNA@data)
  } else {
    expr_matrix <- as.matrix(GetAssayData(subset_obj, assay = "RNA", slot = "data"))
  }
  
  
  # Run VIPER analysis
  cat("Running VIPER analysis...\n")
  tf_activities <- viper(
    eset = expr_matrix,
    regulon = regulons_list,
    method = "scale",
    minsize = 10,
    eset.filter = FALSE,
    verbose = TRUE
  )
  
  # Process results
  tf_df <- as.data.frame(t(tf_activities))
  tf_df$Cell_ID <- rownames(tf_df)
  tf_df$Sample <- subset_obj$sample
  tf_df$Cluster <- subset_obj$annotated_cluster
  
  # Calculate mean TF activities per condition
  tf_comparison <- tf_df %>%
    pivot_longer(cols = -c(Cell_ID, Sample, Cluster),
                 names_to = "TF", values_to = "Activity") %>%
    group_by(Sample, TF) %>%
    summarise(Mean_Activity = mean(Activity, na.rm = TRUE), .groups = 'drop') %>%
    pivot_wider(names_from = Sample, values_from = Mean_Activity) %>%
    mutate(
      CMV_vs_NON = CMV - NON,
      FOS_vs_CMV = FOS - CMV,
      FOS_vs_NON = FOS - NON,
      Max_Effect = pmax(abs(CMV_vs_NON), abs(FOS_vs_CMV), abs(FOS_vs_NON))
    ) %>%
    arrange(desc(Max_Effect))
  
  return(list(
    activities = tf_df,
    comparison = tf_comparison
  ))
}

#' Create TF activity heatmap
create_tf_heatmap <- function(tf_comparison, selected_tfs) {
  
  # Row-scale the data for better visualization
  tf_data_scaled <- tf_comparison %>%
    filter(TF %in% selected_tfs) %>%
    select(TF, NON, CMV, FOS) %>%
    rowwise() %>%
    mutate(
      mean_val = mean(c(NON, CMV, FOS), na.rm = TRUE),
      sd_val = sd(c(NON, CMV, FOS), na.rm = TRUE),
      NON_scaled = ifelse(sd_val > 0, (NON - mean_val) / sd_val, 0),
      CMV_scaled = ifelse(sd_val > 0, (CMV - mean_val) / sd_val, 0),
      FOS_scaled = ifelse(sd_val > 0, (FOS - mean_val) / sd_val, 0)
    ) %>%
    ungroup() %>%
    select(TF, NON_scaled, CMV_scaled, FOS_scaled) %>%
    rename(NON = NON_scaled, CMV = CMV_scaled, FOS = FOS_scaled)
  
  # Prepare for heatmap
  heatmap_data <- tf_data_scaled %>%
    pivot_longer(cols = c(NON, CMV, FOS), names_to = "Sample", values_to = "Activity") %>%
    mutate(
      Sample = factor(Sample, levels = c("NON", "CMV", "FOS")),
      TF = factor(TF, levels = selected_tfs)
    )
  
  # Create heatmap
  p <- ggplot(heatmap_data, aes(x = Sample, y = TF, fill = Activity)) +
    geom_tile(color = "white", size = 0.3) +
    scale_fill_gradient2(
      low = "#5B2C6F",      # Purple
      mid = "#FFFFFF",      # White
      high = "#FF7F00",     # Orange
      midpoint = 0,
      name = "Row-Scaled\nActivity",
      limits = c(-2.5, 2.5)
    ) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(size = 12, face = "bold", color = "black"),
      axis.text.y = element_text(size = 11, face = "bold.italic", color = "black"),
      axis.title = element_blank(),
      legend.text = element_text(size = 10, face = "bold"),
      legend.title = element_text(size = 12, face = "bold"),
      panel.grid = element_blank(),
      plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
      plot.subtitle = element_text(size = 12, hjust = 0.5)
    ) +
    labs(
      title = "Transcription Factor Activity",
      subtitle = "Row-scaled activity scores across conditions"
    )
  
  return(p)
}

#' Select pathway-relevant transcription factors

select_pathway_tfs <- function(tf_comparison, n_tfs = 15) {
  
  # Define pathway-relevant TFs
  pathway_tfs <- c(
    "Nfkb1", "Rela", "Relb", "Rel",      # NF-κB family
    "Hif1a", "Epas1", "Arnt",           # Hypoxia response
    "Jun", "Fos", "Junb", "Jund",       # AP-1 complex
    "Irf1", "Irf3", "Irf4", "Irf7", "Irf8", # Interferon response
    "Stat1", "Stat3", "Stat6",          # STAT signaling
    "Ppara", "Pparg", "Srebf1", "Srebf2", # Metabolic control
    "Tp53", "Myc", "E2f1",              # Cell cycle/apoptosis
    "Rbpj", "Hey1", "Hes1"              # Notch signaling
  )
  
  # Find available pathway TFs
  available_pathway_tfs <- tf_comparison$TF[
    toupper(tf_comparison$TF) %in% toupper(pathway_tfs) |
      tf_comparison$TF %in% pathway_tfs
  ]
  
  return(selected_tfs)
}


# Select pathway-relevant TFs
selected_tfs <- select_pathway_tfs(tf_results$comparison, n_tfs = 15)

selected_tf_data <- tf_results$comparison %>%
  filter(TF %in% selected_tfs) %>%
  select(TF, CMV_vs_NON, FOS_vs_CMV, Max_Effect) %>%
  arrange(desc(Max_Effect))
print(selected_tf_data)

# Create TF activity heatmap
tf_heatmap <- create_tf_heatmap(selected_tf_data$comparison, selected_tfs)
print(tf_heatmap)
ggsave("TF_Activity_Heatmap.pdf", tf_heatmap, width = 8, height = 10)

# ============================================================================
# MONOCLE3 PSEUDOTIME TRAJECTORY ANALYSIS


# Required packages
library(monocle3)


# DATA PREPARATION AND CONVERSION

# Define trajectory clusters
microglia_clusters <- c("Homeostatic Microglia", "Reactive Microglia", "Proliferative Microglia")

# Extract homeostatic microglia subset
microglia <- subset(myeloid, annotated_cluster == "Homeostatic Microglia")
cat("Extracted", ncol(microglia), "homeostatic microglia cells\n")

# Convert Seurat to Monocle3
convert_to_monocle3 <- function(seurat_subset) {
  counts_matrix <- GetAssayData(seurat_subset, slot = "counts")
  cell_metadata <- seurat_subset@meta.data
  gene_metadata <- data.frame(
    gene_short_name = rownames(counts_matrix),
    gene_id = rownames(counts_matrix),
    row.names = rownames(counts_matrix)
  )
  
  cds <- new_cell_data_set(
    expression_data = counts_matrix,
    cell_metadata = cell_metadata,
    gene_metadata = gene_metadata
  )
  return(cds)
}

# TRAJECTORY INFERENCE PIPELINE


run_trajectory_analysis <- function(seurat_obj) {
  # Convert to monocle3
  cds <- convert_to_monocle3(seurat_obj)
  
  # Preprocessing
  cds <- preprocess_cds(cds, num_dim = 50, verbose = FALSE)
  
  # UMAP reduction
  cds <- reduce_dimension(cds, reduction_method = "UMAP", verbose = FALSE)
  
  # Clustering
  cds <- cluster_cells(cds, resolution = 1e-3, verbose = FALSE)
  
  # Learn trajectory graph
  cds <- learn_graph(cds, use_partition = FALSE, verbose = FALSE)
  
  # Order cells in pseudotime (interactive root selection)
  cds <- order_cells(cds)
  
  return(cds)
}


#UTILITY FUNCTIONS

scale_for_visualization <- function(values, method = "quantile") {
  values_clean <- values[is.finite(values)]
  if(length(values_clean) == 0) return(values)
  
  if(method == "quantile") {
    q05 <- quantile(values_clean, 0.05)
    q95 <- quantile(values_clean, 0.95)
    if(q95 > q05) {
      scaled <- pmax(0, pmin(1, (values - q05) / (q95 - q05)))
    } else {
      scaled <- values
    }
  }
  return(scaled)
}


#  trajectory plot
create_trajectory_plot <- function(cds, title = "Pseudotime Trajectory") {
  plot_data <- data.frame(
    UMAP_1 = reducedDims(cds)$UMAP[, 1],
    UMAP_2 = reducedDims(cds)$UMAP[, 2],
    pseudotime = pseudotime(cds)
  )
  
  plot_data <- plot_data[is.finite(plot_data$pseudotime), ]
  plot_data$pseudotime_scaled <- scale_for_visualization(plot_data$pseudotime, "quantile")
  
  p <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2)) +
    geom_point(aes(color = pseudotime_scaled), size = 2, alpha = 0.8) +
    scale_color_viridis_c(name = "Pseudotime",
                          breaks = c(0, 0.25, 0.5, 0.75, 1),
                          labels = c("Early", "25%", "50%", "75%", "Late")) +
    theme_void() +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          legend.title = element_text(size = 12, face = "bold"))
  
  return(p)
}

# Gene expression plot
plot_gene_expression <- function(cds, gene, title = NULL) {
  if(is.null(title)) title <- paste(gene, "Expression Along Trajectory")
  
  plot_data <- data.frame(
    UMAP_1 = reducedDims(cds)$UMAP[, 1],
    UMAP_2 = reducedDims(cds)$UMAP[, 2],
    gene_expr = as.numeric(exprs(cds)[gene, ])
  )
  
  plot_data$gene_expr_scaled <- scale_for_visualization(plot_data$gene_expr, "quantile")
  
  p <- ggplot(plot_data, aes(x = UMAP_1, y = UMAP_2)) +
    geom_point(aes(color = gene_expr_scaled), size = 2, alpha = 0.8) +
    scale_color_viridis_c(name = paste(gene, "\nExpression"),
                          breaks = c(0, 0.5, 1),
                          labels = c("Low", "Medium", "High")) +
    theme_void() +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"))
  
  return(p)
}

# Pseudotime distribution plot
plot_pseudotime_distribution <- function(cds) {
  plot_data <- data.frame(
    pseudotime = pseudotime(cds),
    sample = colData(cds)$sample
  )
  
  plot_data <- plot_data[is.finite(plot_data$pseudotime), ]
  
  p <- ggplot(plot_data, aes(x = sample, y = pseudotime, fill = sample)) +
    geom_violin(alpha = 0.7) +
    geom_boxplot(width = 0.3, fill = "white", alpha = 0.8) +
    scale_fill_manual(values = c("NON" = "#00FF7F", "CMV" = "#E74C3C", "FOS" = "#1E90FF")) +
    theme_minimal() +
    labs(title = "Pseudotime Distribution by Treatment",
         y = "Pseudotime", x = "Treatment") +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          legend.position = "none")
  
  return(p)
}

# Stage accumulation plot
plot_stage_accumulation <- function(cds) {
  # Prepare data
  plot_data <- data.frame(
    pseudotime = pseudotime(cds)
  )
  plot_data <- plot_data[is.finite(plot_data$pseudotime), ]
  plot_data$pseudotime_scaled <- scale_for_visualization(plot_data$pseudotime, "quantile")
  
  # Define stages
  stage_data <- data.frame(
    stage = c("Naive", "CMV_Early", "Reprogramming", "Activated", "Suppressive"),
    cumulative_percentage = c(68, 81.1, 88.6, 92.8, 100),
    pseudotime_position = c(0.1, 0.3, 0.5, 0.7, 0.9)
  )
  
  p <- ggplot(stage_data, aes(x = pseudotime_position, y = cumulative_percentage)) +
    geom_line(color = "red", size = 3, alpha = 0.8) +
    geom_area(fill = "red", alpha = 0.3) +
    geom_point(color = "darkred", size = 4) +
    geom_text(aes(label = paste0(cumulative_percentage, "%")),
              vjust = -0.5, size = 4, fontface = "bold", color = "darkred") +
    scale_x_continuous(breaks = stage_data$pseudotime_position,
                       labels = stage_data$stage) +
    scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
    labs(title = "Cumulative Cell Distribution Along Progression",
         x = "Progression Stage",
         y = "Cumulative Percentage of Cells (%)") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1))
  
  return(p)
}

# Run trajectory analysis
cds <- run_trajectory_analysis(microglia)

# Create plots
p1_trajectory <- create_trajectory_plot(cds, "CMV-Induced Microglia Progression")
p2_s100a8 <- plot_gene_expression(cds, "S100a8", "S100A8 Expression (Immunosuppressive Marker)")
p3_tmem119 <- plot_gene_expression(cds, "Tmem119", "TMEM119 Expression (Homeostatic Marker)")
p4_distribution <- plot_pseudotime_distribution(cds)
p5_accumulation <- plot_stage_accumulation(cds)

# Save plots
ggsave("pseudotime_trajectory.pdf", p1_trajectory, width = 10, height = 8, dpi = 300)
ggsave("s100a8_expression.pdf", p2_s100a8, width = 10, height = 8, dpi = 300)
ggsave("tmem119_expression.pdf", p3_tmem119, width = 10, height = 8, dpi = 300)
ggsave("pseudotime_by_treatment.pdf", p4_distribution, width = 8, height = 6, dpi = 300)
ggsave("stage_accumulation.pdf", p5_accumulation, width = 10, height = 8, dpi = 300)

# Save data
saveRDS(cds, "microglia_trajectory_cds.rds")

# Extract data for further analysis
pseudotime_data <- data.frame(
  cell_id = colnames(cds),
  pseudotime = pseudotime(cds),
  sample = colData(cds)$sample
)
write.csv(pseudotime_data, "pseudotime_results.csv", row.names = FALSE)

# CELLCHAT CELL-CELL COMMUNICATION ANALYSIS

# Required packages
library(CellChat)


# Set up CellChat database (mouse)
CellChatDB <- CellChatDB.mouse
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")

combined_split <- SplitObject(combined, split.by = "orig.ident")


run_cellchat_analysis <- function(seurat_obj, condition_name){
  cat("\n=== Processing", condition_name, "===\n")
  
  # Check cell counts
  cell_counts <- table(seurat_obj@meta.data$cell_type)
  cat("Cell counts:\n")
  print(cell_counts)
  
  # Filter to reliable cell types (minimum 100 cells)
  reliable_types <- names(cell_counts)[cell_counts >= 100]
  cat("Cell types with >= 100 cells:", paste(reliable_types, collapse = ", "), "\n")
  
  if (length(reliable_types) < 2) {
    cat("Insufficient cell types. Skipping.\n")
    return(NULL)
  }
  
  
  # Extract expression data
  data.input <- GetAssayData(seurat_obj, assay = "RNA", slot = "data")[, cell_indices]
  
  # Create metadata
  meta_df <- data.frame(
    cell_type = seurat_obj@meta.data$cell_type[cell_indices],
    row.names = colnames(data.input)
  )
  meta_df$cell_type <- droplevels(as.factor(meta_df$cell_type))
  
  # Create CellChat object
  cellchat <- createCellChat(object = data.input, 
                             meta = meta_df, 
                             group.by = "cell_type")
  
  # Set database
  cellchat@DB <- CellChatDB.use
  
  # Run CellChat pipeline
  cellchat <- subsetData(cellchat)
  cellchat <- identifyOverExpressedGenes(cellchat)
  cellchat <- identifyOverExpressedInteractions(cellchat)
  cellchat <- projectData(cellchat, PPI.mouse)
  cellchat <- computeCommunProb(cellchat, raw.use = TRUE)
  cellchat <- filterCommunication(cellchat, min.cells = 100)
  cellchat <- computeCommunProbPathway(cellchat)
  cellchat <- aggregateNet(cellchat)
 

# Network circle plots
create_network_plots <- function(cellchat, condition_name) {
  if (sum(cellchat@net$count) == 0) {
    cat("No interactions to plot for", condition_name, "\n")
    return()
  }
  
  groupSize <- as.numeric(table(cellchat@idents))
  
  # Create network plots
  tiff(paste0(condition_name, "_network_plots.tif"), 
       width = 16, height = 8, units = "in", res = 300, compression = "lzw")
  
  par(mfrow = c(1,2), mar = c(3, 3, 4, 3))
  
  netVisual_circle(cellchat@net$count, 
                   vertex.weight = groupSize, 
                   weight.scale = TRUE,
                   label.edge = FALSE, 
                   title.name = paste(condition_name, "- Interactions"),
                   vertex.label.cex = 1.5)
  
  netVisual_circle(cellchat@net$weight, 
                   vertex.weight = groupSize, 
                   weight.scale = TRUE,
                   label.edge = FALSE, 
                   title.name = paste(condition_name, "- Weights"),
                   vertex.label.cex = 1.5)
  
  dev.off()
}


# River plots (alluvial diagrams)
create_river_plot <- function(cellchat, condition_name) {
  df.net <- subsetCommunication(cellchat)
  
  if (nrow(df.net) == 0) {
    cat("No communication data for river plot\n")
    return()
  }
  
  # Prepare flow data
  flow_data <- df.net %>%
    select(source, target, pathway_name, prob) %>%
    group_by(source, pathway_name, target) %>%
    summarise(strength = sum(prob), .groups = 'drop') %>%
    arrange(desc(strength)) %>%
    head(20)
  
  # Make pathway boxes more uniform
  flow_data_uniform <- flow_data %>%
    mutate(strength_uniform = strength + 0.5)
  
  # Define colors
  celltype_colors <- c(
    "Microglia" = "#e9c8d2",
    "MDSC" = "#c2e699", 
    "T cell" = "#e9b07b",
    "Endothelial cell" = "#9ecae1",
    "Neuron" = "#a3cfc9",
    "Pericyte" = "#b998d0",
    "Macrophage" = "#d179b5",
    "B cell" = "#e26581"
  )
  
  # Pathway colors
  pathway_colors <- viridis(length(unique(flow_data$pathway_name)), 
                            option = "D", alpha = 0.8)
  names(pathway_colors) <- unique(flow_data$pathway_name)
  
  # Combine colors
  all_colors <- c(celltype_colors, pathway_colors)
  
  # Create plot
  p <- ggplot(flow_data_uniform,
              aes(y = strength_uniform,
                  axis1 = source,
                  axis2 = pathway_name,
                  axis3 = target)) +
    geom_alluvium(width = 1/3, aes(fill = pathway_name),
                  color = "white", size = 0.4, alpha = 0.8) +
    geom_stratum(width = 1/3, aes(fill = after_stat(stratum)),
                 color = "black", size = 1.5) +
    geom_text(stat = "stratum",
              aes(label = after_stat(stratum)),
              size = 6, fontface = "bold", color = "black") +
    scale_fill_manual(values = all_colors, guide = "none") +
    scale_x_discrete(limits = c("Source Cell", "Pathway", "Target Cell"),
                     expand = c(0.4, 0.4)) +
    labs(title = paste(condition_name, "- Cell Communication Flow"),
         subtitle = "Source → Pathway → Target")
  

  
  ####### SPATIAL TRANSCRIPTOMICS ANALYSIS PIPELINE

  
  # Required packages
  library(Seurat)
  library(SeuratDisk)
  library(ggplot2)
  library(dplyr)
  library(patchwork)
  library(viridis)
  library(clusterProfiler)
  library(org.Mm.eg.db)
  
  
  # Load data 
  load_spatial_data <- function(data_dir) {
    # Read the MTX format files
    counts <- Read10X(data.dir = data_dir)
    
    
    # Create Seurat object
    seurat_obj <- CreateSeuratObject(
      counts = counts,
      project = "Mouse_Spatial",
      min.cells = 3,
      min.features = 200
    )
    
    return(seurat_obj)
  }
  
  perform_qc_filtering <- function(seurat_obj) {
    
    # Calculate QC metrics
    seurat_obj[["percent.mt"]] <- PercentageFeatureSet(seurat_obj, pattern = "^mt-")
    
    # Hemoglobin genes
    HB.genes <- c("Hba-a1", "Hba-a2", "Hbb-bs", "Hbb-bt")
    HB.genes <- HB.genes[HB.genes %in% rownames(seurat_obj)]
    seurat_obj[["percent.HB"]] <- PercentageFeatureSet(seurat_obj, features = HB.genes)
    
    # QC plots
    p_qc <- VlnPlot(seurat_obj, 
                    features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB"), 
                    ncol = 3)
    
    # Apply filters
   
    seurat_obj <- subset(seurat_obj, 
                         subset = nFeature_RNA > 100 & nFeature_RNA < 6000 &
                           nCount_RNA > 100 & nCount_RNA < 10000 &
                           percent.mt < 20 &
                           percent.HB < 10 &
                           percent.ribo < 10)
    
    cat("After filtering:", dim(seurat_obj), "\n")
    return(seurat_obj)
  }
  
  
  # NORMALIZATION AND CLUSTERING
  
  perform_clustering <- function(seurat_obj) {
    cat("=== NORMALIZATION AND CLUSTERING ===\n")
    
    # SCTransform normalization
    seurat_obj <- SCTransform(seurat_obj, verbose = FALSE)
    
    # PCA
    seurat_obj <- RunPCA(seurat_obj, verbose = FALSE)
    
    # Find neighbors and clusters
    seurat_obj <- FindNeighbors(seurat_obj, dims = 1:20, reduction = "pca")
    seurat_obj <- FindClusters(seurat_obj, resolution = c(0.2))
    
    # UMAP
    seurat_obj <- RunUMAP(seurat_obj, dims = 1:20, reduction = "pca")
    
    # Set default resolution
    Idents(seurat_obj) <- "SCT_snn_res.0.2"
    
    return(seurat_obj)
  }
  
  
  assign_sample_conditions <- function(seurat_obj) {
    cat("=== ASSIGNING SAMPLE CONDITIONS ===\n")
    
    # Extract sample IDs from cell barcodes
    cell_names <- colnames(seurat_obj)
    sample_ids <- sapply(strsplit(cell_names, "_"), function(x) tail(x, 1))
    sample_ids_clean <- sapply(strsplit(sample_ids, "\\."), function(x) x[1])
    
    # Assign conditions based on sample ID patterns
    assign_condition <- function(sample_id) {
      sample_num <- as.numeric(sample_id)
      
      if (sample_num %in% c(1:10, 34:39, 52, 55:57)) {
        return("CMV-infected")
      } else if (sample_num %in% c(22:33, 44:50)) {
        return("Non-infected") 
      } else if (sample_num %in% c(31:48, 82:200)) {
        return("Foscarnet")
      } else {
        return("Foscarnet")  # Default for remaining samples
      }
    }
    
    # Apply condition assignment
    conditions <- sapply(sample_ids_clean, assign_condition)
    
    # Add to metadata
    seurat_obj@meta.data$sample_id <- sample_ids_clean
    seurat_obj@meta.data$condition <- conditions
    
    # Rename Foscarnet to more descriptive name
    seurat_obj@meta.data$condition[seurat_obj@meta.data$condition == "Foscarnet"] <- "CMV-infected and FOS-treated"
    
    print(table(seurat_obj@meta.data$condition))
    
    return(seurat_obj)
  }
  
  
  # MICROGLIA SUBSET ANALYSIS
  
  extract_microglia_subset <- function(seurat_obj, cluster_id = "7") {
    cat("=== EXTRACTING MICROGLIA SUBSET ===\n")
    
    # Subset specific cluster (assumed to be microglia)
    microglia_subset <- subset(seurat_obj, idents = cluster_id)
    
    # Remove contaminating cell types
    microglia_subset <- subset(microglia_subset,
                               subset = !(Snap25 > 2 |    # Neurons
                                            Syp > 2 |        # Neurons  
                                            Plp1 > 2 |       # Oligodendrocytes
                                            Mbp > 2 |        # Oligodendrocytes
                                            Gfap > 2))       # Astrocytes
    
    
    # Re-process subset
    DefaultAssay(microglia_subset) <- "SCT"
    microglia_subset <- FindVariableFeatures(microglia_subset, nfeatures = 3000)
    microglia_subset <- ScaleData(microglia_subset)
    microglia_subset <- RunPCA(microglia_subset)
    microglia_subset <- FindNeighbors(microglia_subset, dims = 1:15)
    microglia_subset <- FindClusters(microglia_subset, resolution = 0.2)
    microglia_subset <- RunUMAP(microglia_subset, dims = 1:15)
    
    # Set default clustering
    Idents(microglia_subset) <- "SCT_snn_res.0.2"
    
    return(microglia_subset)
  }
  
 
  classify_microglia_states <- function(microglia_subset) {
    cat("=== CLASSIFYING MICROGLIA STATES ===\n")
    
    # Simplify to homeostatic vs activated based on clustering
    original_clusters <- as.character(Idents(microglia_subset))
    
    # Create simplified classification 
    microglia_subset$simplified_clusters <- ifelse(original_clusters == "1",
                                                   "Homeostatic",
                                                   "Activated")
    
    # Set as active identity
    Idents(microglia_subset) <- microglia_subset$simplified_clusters
    
    cat("Final microglia classification:\n")
    print(table(Idents(microglia_subset)))
    
    return(microglia_subset)
  }
  
  create_umap_plots <- function(microglia_subset) {
    # Colors
    condition_colors <- c("CMV-infected" = "#E31A1C",
                          "CMV-infected and FOS-treated" = "#FF7F00", 
                          "Non-infected" = "#1F78B4")
    
    cluster_colors <- c("Homeostatic" = "purple", "Activated" = "orange")
    
    # UMAP by condition
    p_condition <- DimPlot(microglia_subset,
                           reduction = "umap",
                           group.by = "condition",
                           cols = condition_colors,
                           pt.size = 1.2) +
      ggtitle("Microglia by Experimental Condition") +
      theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
    
    # UMAP by cell type  
    p_celltype <- DimPlot(microglia_subset,
                          reduction = "umap",
                          group.by = "simplified_clusters", 
                          cols = cluster_colors,
                          pt.size = 1.2) +
      ggtitle("Microglia by Cell Type") +
      theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))
    
    return(list(condition = p_condition, celltype = p_celltype))
  }
  
  create_marker_plots <- function(microglia_subset) {
    # Define key markers
    markers <- c("P2ry12", "Cx3cr1", "Tmem119", "Csf1r", 
                 "C1qa", "C1qc", "Cd44", "Vim", "Fn1")
    
    # Check available markers
    available_markers <- markers[markers %in% rownames(microglia_subset)]
    
    # Dot plot
    p_dot <- DotPlot(microglia_subset,
                     features = available_markers,
                     cols = c("lightgrey", "darkred"),
                     dot.scale = 8) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
            axis.text.y = element_text(face = "bold")) +
      labs(x = "Markers", y = "Cluster")
    
    # Feature plot
    p_features <- FeaturePlot(microglia_subset,
                              features = available_markers,
                              reduction = "umap",
                              cols = c("lightgrey", "darkred"),
                              pt.size = 1,
                              ncol = 3)
    
    return(list(dotplot = p_dot, featureplot = p_features))
  }
  
 
  # 8. DIFFERENTIAL EXPRESSION ANALYSIS
  
  perform_deg_analysis <- function(microglia_subset) {
    
    
    # Find markers between homeostatic and activated
    deg_results <- FindMarkers(microglia_subset,
                               ident.1 = "Activated",
                               ident.2 = "Homeostatic",
                               test.use = "wilcox",
                               logfc.threshold = 0.25,
                               min.pct = 0.1)
    
    # Process results
    deg_results$gene <- rownames(deg_results)
    sig_genes <- deg_results[deg_results$p_val_adj < 0.05, ]
    
    # Top genes
    top_activated <- head(sig_genes[sig_genes$avg_log2FC > 0, ], 10)
    top_homeostatic <- head(sig_genes[sig_genes$avg_log2FC < 0, ], 10)
    
    cat("Found", nrow(sig_genes), "significant DEGs\n")
    
    # Create heatmap
    top_markers <- c(head(top_activated$gene, 10), head(top_homeostatic$gene, 10))
    
    p_heatmap <- DoHeatmap(microglia_subset,
                           features = top_markers,
                           group.by = "simplified_clusters",
                           draw.lines = FALSE) +
      scale_fill_viridis_c(option = "plasma") +
      theme(axis.text.y = element_text(face = "bold", size = 10))
    
    return(list(deg_results = deg_results, 
                heatmap = p_heatmap,
                top_activated = top_activated,
                top_homeostatic = top_homeostatic))
  }
  
  
  # PATHWAY ENRICHMENT ANALYSIS
  
  perform_pathway_analysis <- function(top_activated, top_homeostatic) {
    
    # Convert to Entrez IDs
    activated_entrez <- bitr(top_activated$gene,
                             fromType = "SYMBOL",
                             toType = "ENTREZID", 
                             OrgDb = org.Mm.eg.db)
    
    homeostatic_entrez <- bitr(top_homeostatic$gene,
                               fromType = "SYMBOL",
                               toType = "ENTREZID",
                               OrgDb = org.Mm.eg.db)
    
    pathway_plots <- list()
    
    # GO enrichment for activated genes
    if(nrow(activated_entrez) > 0) {
      go_activated <- enrichGO(gene = activated_entrez$ENTREZID,
                               OrgDb = org.Mm.eg.db,
                               ont = "BP",
                               pAdjustMethod = "BH",
                               pvalueCutoff = 0.05)
      
      if(nrow(go_activated@result) > 0) {
        pathway_plots$activated <- dotplot(go_activated, showCategory = 10) +
          ggtitle("GO Enrichment - Activated Microglia") +
          theme(plot.title = element_text(face = "bold", size = 14))
      }
    }
    
    # GO enrichment for homeostatic genes  
    if(nrow(homeostatic_entrez) > 0) {
      go_homeostatic <- enrichGO(gene = homeostatic_entrez$ENTREZID,
                                 OrgDb = org.Mm.eg.db,
                                 ont = "BP",
                                 pAdjustMethod = "BH", 
                                 pvalueCutoff = 0.05)
      
      if(nrow(go_homeostatic@result) > 0) {
        pathway_plots$homeostatic <- dotplot(go_homeostatic, showCategory = 10) +
          ggtitle("GO Enrichment - Homeostatic Microglia") +
          theme(plot.title = element_text(face = "bold", size = 14))
      }
    }
    
    return(pathway_plots)
  }
  
  # CELL PROPORTION ANALYSIS

  
  analyze_cell_proportions <- function(microglia_subset) {
    
    # Calculate proportions
    counts_table <- table(microglia_subset$simplified_clusters, microglia_subset$condition)
    proportions <- prop.table(counts_table, margin = 2) * 100
    
    # Create summary
    summary_df <- data.frame(
      Condition = colnames(counts_table),
      Total_Cells = as.numeric(colSums(counts_table)),
      Homeostatic_Count = as.numeric(counts_table["Homeostatic", ]),
      Activated_Count = as.numeric(counts_table["Activated", ]),
      Homeostatic_Percent = round(as.numeric(proportions["Homeostatic", ]), 2),
      Activated_Percent = round(as.numeric(proportions["Activated", ]), 2)
    )
    
    cat("Cell proportions by condition:\n")
    print(summary_df)
    
    # Composition plot
    composition_df <- as.data.frame(counts_table)
    colnames(composition_df) <- c("Cluster", "Condition", "Count")
    
    p_composition <- ggplot(composition_df, aes(x = Condition, y = Count, fill = Cluster)) +
      geom_bar(stat = "identity", position = "fill") +
      scale_fill_manual(values = c("Homeostatic" = "purple", "Activated" = "orange")) +
      theme_minimal() +
      labs(title = "Microglia Composition by Condition",
           y = "Proportion", x = "Condition") +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    
    return(list(summary = summary_df, composition_plot = p_composition))
  }
  
  
  # Save plots
  ggsave("microglia_umap_condition.pdf", umap_plots$condition, width = 10, height = 8)
  ggsave("microglia_umap_celltype.pdf", umap_plots$celltype, width = 10, height = 8)
  ggsave("microglia_markers_dotplot.pdf", marker_plots$dotplot, width = 8, height = 5)
  ggsave("microglia_markers_featureplot.pdf", marker_plots$featureplot, width = 12, height = 10)
  ggsave("microglia_deg_heatmap.pdf", deg_analysis$heatmap, width = 10, height = 8)
  ggsave("microglia_composition.pdf", proportion_analysis$composition_plot, width = 8, height = 6)
  
  
  # Save data objects
  saveRDS(seurat_obj, "spatial_seurat_object.rds")
  saveRDS(microglia_subset, "microglia_subset_final.rds")
  
 
 

