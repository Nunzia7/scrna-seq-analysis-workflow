# Copy to config.R and adjust for your dataset. Paths are relative to this project.
config <- list(
  sample_sheet = "samples.csv",
  output_dir = "results",
  species = "mouse", # "mouse" uses ImmGen; "human" uses Blueprint/ENCODE
  reference_rds = NA_character_, # Optional local SingleCellExperiment reference
  reference_label = "label.fine", # Column in colData(reference)
  mitochondrial_pattern = "^mt-", # Use "^MT-" for human gene symbols
  min_features_quantile = 0.05,
  max_features_quantile = 0.95,
  min_counts = 3,
  max_mito_percent = NA_real_, # Set a percentage, e.g. 20, to filter cells
  remove_doublets = TRUE,
  pca_dims = 1:10,
  cluster_resolution = 0.8,
  subcluster_resolution = 0.5,
  subcluster_groups = list(), # e.g. list(myeloid = c("Macrophages", "Monocytes"))
  marker_min_pct = 0.25,
  marker_logfc_threshold = 0.25,
  seed = 123
)
