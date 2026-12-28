args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript R/run_analysis.R config.R")
config_path <- normalizePath(args[[1]], mustWork = TRUE)
project_dir <- dirname(config_path)
source(config_path, local = TRUE)
if (!exists("config") || !is.list(config)) stop("config.R must define a config list")

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

resolve_path <- function(path) {
  if (length(path) != 1L || is.na(path) || !nzchar(path)) stop("Empty path in configuration")
  if (startsWith(path, "/") || grepl("^[A-Za-z]:", path)) path else file.path(project_dir, path)
}
output_dir <- resolve_path(config$output_dir)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
plot_dir <- file.path(output_dir, "plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)

sample_sheet <- read.csv(resolve_path(config$sample_sheet), stringsAsFactors = FALSE)
required <- c("sample_id", "input_h5", "batch", "condition")
if (!all(required %in% names(sample_sheet))) {
  stop("Sample sheet needs columns: ", paste(required, collapse = ", "))
}
if (nrow(sample_sheet) < 1L || anyNA(sample_sheet[required]) ||
    any(!nzchar(as.matrix(sample_sheet[required]))) ||
    anyDuplicated(sample_sheet$sample_id)) {
  stop("Sample sheet must have nonempty fields and unique sample_id values")
}
if (any(!grepl("^[A-Za-z0-9_-]+$", sample_sheet$sample_id))) {
  stop("sample_id may contain only letters, numbers, underscores, and hyphens")
}
if (!config$species %in% c("mouse", "human")) stop("species must be mouse or human")
if (length(config$pca_dims) < 2L || any(config$pca_dims < 1L)) stop("Set at least two positive pca_dims")
if (config$min_features_quantile < 0 || config$max_features_quantile > 1 ||
    config$min_features_quantile >= config$max_features_quantile) {
  stop("Feature quantiles must satisfy 0 <= min < max <= 1")
}
set.seed(config$seed)

seurat_list <- vector("list", nrow(sample_sheet))
names(seurat_list) <- sample_sheet$sample_id
qc_rows <- vector("list", nrow(sample_sheet))

for (i in seq_len(nrow(sample_sheet))) {
  sample_id <- sample_sheet$sample_id[[i]]
  input_h5 <- resolve_path(sample_sheet$input_h5[[i]])
  if (!file.exists(input_h5)) stop("Missing input for ", sample_id, ": ", input_h5)
  message("QC: ", sample_id)
  counts <- Seurat::Read10X_h5(input_h5)
  if (is.list(counts)) {
    if (!"Gene Expression" %in% names(counts)) stop("No Gene Expression assay in ", input_h5)
    counts <- counts[["Gene Expression"]]
  }
  obj <- Seurat::CreateSeuratObject(counts = counts, project = sample_id)
  obj$sample_id <- sample_id
  obj$batch <- sample_sheet$batch[[i]]
  obj$condition <- sample_sheet$condition[[i]]
  obj[["percent.mt"]] <- Seurat::PercentageFeatureSet(obj, pattern = config$mitochondrial_pattern)
  n_initial <- ncol(obj)
  if (n_initial < 20L) stop("Too few cells for QC in ", sample_id)

  qc_plot <- Seurat::VlnPlot(obj, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3)
  ggplot2::ggsave(file.path(plot_dir, paste0("qc_", sample_id, ".png")), qc_plot,
                  width = 10, height = 4, dpi = 150)
  min_features <- as.numeric(stats::quantile(obj$nFeature_RNA, config$min_features_quantile))
  max_features <- as.numeric(stats::quantile(obj$nFeature_RNA, config$max_features_quantile))
  keep <- obj$nFeature_RNA > min_features & obj$nFeature_RNA < max_features &
    obj$nCount_RNA > config$min_counts
  if (!is.na(config$max_mito_percent)) keep <- keep & obj$percent.mt < config$max_mito_percent
  obj <- subset(obj, cells = colnames(obj)[keep])
  n_post_qc <- ncol(obj)
  if (n_post_qc < 20L) stop("Too few cells after QC in ", sample_id)

  if (isTRUE(config$remove_doublets)) {
    sce <- Seurat::as.SingleCellExperiment(obj)
    sce <- scDblFinder::scDblFinder(sce)
    obj$scDblFinder <- sce$scDblFinder.class
    obj <- subset(obj, cells = colnames(obj)[obj$scDblFinder == "singlet"])
  }
  n_post_doublet <- ncol(obj)
  if (n_post_doublet < 20L) stop("Too few cells after doublet filtering in ", sample_id)
  obj <- Seurat::SCTransform(obj, vst.flavor = "v2", verbose = FALSE)
  seurat_list[[i]] <- obj
  qc_rows[[i]] <- data.frame(sample_id, n_initial, n_post_qc, n_post_doublet)
}

qc_summary <- do.call(rbind, qc_rows)
utils::write.csv(qc_summary, file.path(output_dir, "qc_summary.csv"), row.names = FALSE)
saveRDS(seurat_list, file.path(output_dir, "samples_sct.rds"))

# Retain features variable in at least two samples, as in the source analysis.
feature_counts <- table(unlist(lapply(seurat_list, Seurat::VariableFeatures)))
shared_features <- names(feature_counts)[feature_counts >= min(2L, length(seurat_list))]
if (length(shared_features) <= max(config$pca_dims)) {
  stop("Too few shared variable features for the requested PCA dimensions")
}
seurat_list <- lapply(seurat_list, function(obj) {
  Seurat::VariableFeatures(obj) <- shared_features
  obj
})
merged <- if (length(seurat_list) == 1L) seurat_list[[1L]] else
  merge(seurat_list[[1L]], y = seurat_list[-1L], add.cell.ids = names(seurat_list))
merged <- Seurat::RunPCA(merged, features = shared_features,
                         npcs = max(config$pca_dims), verbose = FALSE)
saveRDS(merged, file.path(output_dir, "merged.rds"))

reduction <- "pca"
if (length(unique(merged$batch)) > 1L) {
  merged <- harmony::RunHarmony(merged, group.by.vars = "batch",
                                dims.use = config$pca_dims, reduction.use = "pca")
  reduction <- "harmony"
}
merged <- Seurat::RunUMAP(merged, reduction = reduction, dims = config$pca_dims,
                          seed.use = config$seed)
merged <- Seurat::FindNeighbors(merged, reduction = reduction, dims = config$pca_dims)
merged <- Seurat::FindClusters(merged, resolution = config$cluster_resolution)
saveRDS(merged, file.path(output_dir, "clustered.rds"))
for (field in c("sample_id", "batch", "condition", "seurat_clusters")) {
  p <- Seurat::DimPlot(merged, reduction = "umap", group.by = field)
  ggplot2::ggsave(file.path(plot_dir, paste0("umap_", field, ".png")), p,
                  width = 8, height = 6, dpi = 150)
}

reference <- if (!is.na(config$reference_rds)) readRDS(resolve_path(config$reference_rds)) else
  if (config$species == "mouse") celldex::ImmGenData() else celldex::BlueprintEncodeData()
if (!config$reference_label %in% names(SummarizedExperiment::colData(reference))) {
  stop("Reference is missing label column: ", config$reference_label)
}
labels <- SummarizedExperiment::colData(reference)[[config$reference_label]]
query <- Seurat::GetAssayData(merged, assay = "SCT", layer = "data")
prediction <- SingleR::SingleR(test = query, ref = reference, labels = labels)
merged$SingleR_label <- prediction$labels
cluster_prediction <- SingleR::SingleR(test = query, ref = reference, labels = labels,
                                        clusters = as.character(merged$seurat_clusters))
cluster_labels <- stats::setNames(cluster_prediction$labels, rownames(cluster_prediction))
merged$SingleR_cluster_label <- unname(cluster_labels[as.character(merged$seurat_clusters)])
saveRDS(merged, file.path(output_dir, "annotated.rds"))
utils::write.csv(merged@meta.data, file.path(output_dir, "cell_metadata.csv"))
p <- Seurat::DimPlot(merged, reduction = "umap", group.by = "SingleR_cluster_label", label = TRUE)
ggplot2::ggsave(file.path(plot_dir, "umap_annotation.png"), p, width = 10, height = 7, dpi = 150)

# Optional reclustering of cell groups selected by automatic cluster labels.
if (length(config$subcluster_groups) > 0L) {
  if (is.null(names(config$subcluster_groups)) ||
      any(!grepl("^[A-Za-z0-9_-]+$", names(config$subcluster_groups)))) {
    stop("subcluster_groups must have safe, nonempty group names")
  }
  subcluster_dir <- file.path(output_dir, "subclusters")
  dir.create(subcluster_dir, showWarnings = FALSE)
  for (group_name in names(config$subcluster_groups)) {
    cells <- colnames(merged)[merged$SingleR_cluster_label %in% config$subcluster_groups[[group_name]]]
    if (length(cells) < 30L) {
      warning("Skipping subcluster group with fewer than 30 cells: ", group_name)
      next
    }
    sub <- subset(merged, cells = cells)
    sub <- Seurat::RunPCA(sub, npcs = max(config$pca_dims), verbose = FALSE)
    sub_reduction <- "pca"
    if (length(unique(sub$batch)) > 1L) {
      sub <- harmony::RunHarmony(sub, group.by.vars = "batch",
                                 dims.use = config$pca_dims, reduction.use = "pca")
      sub_reduction <- "harmony"
    }
    sub <- Seurat::RunUMAP(sub, reduction = sub_reduction, dims = config$pca_dims,
                           seed.use = config$seed)
    sub <- Seurat::FindNeighbors(sub, reduction = sub_reduction, dims = config$pca_dims)
    sub <- Seurat::FindClusters(sub, resolution = config$subcluster_resolution)
    saveRDS(sub, file.path(subcluster_dir, paste0(group_name, ".rds")))
    p <- Seurat::DimPlot(sub, reduction = "umap", label = TRUE)
    ggplot2::ggsave(file.path(subcluster_dir, paste0(group_name, "_umap.png")), p,
                    width = 8, height = 6, dpi = 150)
  }
}

Seurat::DefaultAssay(merged) <- "SCT"
merged <- Seurat::PrepSCTFindMarkers(merged)
markers <- Seurat::FindAllMarkers(merged, only.pos = TRUE,
                                  min.pct = config$marker_min_pct,
                                  logfc.threshold = config$marker_logfc_threshold)
utils::write.csv(markers, file.path(output_dir, "cluster_markers.csv"), row.names = FALSE)

composition <- as.data.frame(table(condition = merged$condition,
                                   cell_type = merged$SingleR_cluster_label))
composition <- composition[composition$Freq > 0L, ]
composition$percent <- ave(composition$Freq, composition$condition,
                           FUN = function(x) 100 * x / sum(x))
utils::write.csv(composition, file.path(output_dir, "cell_composition.csv"), row.names = FALSE)
p <- ggplot2::ggplot(composition, ggplot2::aes(x = condition, y = percent, fill = cell_type)) +
  ggplot2::geom_col() + ggplot2::labs(x = "Condition", y = "Cells (%)", fill = "Cell type") +
  ggplot2::theme_minimal()
ggplot2::ggsave(file.path(plot_dir, "cell_composition.png"), p, width = 10, height = 6, dpi = 150)
message("Analysis complete: ", output_dir)
