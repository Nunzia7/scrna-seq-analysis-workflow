# scRNA-seq analysis workflow

A reusable R workflow for recent single-cell RNA-seq analyses. It performs per-sample QC, optional `scDblFinder` filtering, SCTransform, Harmony batch correction, clustering, SingleR annotation, marker discovery, and cell-composition plots. It does not contain study data or private paths.

## Project layout

| File | Purpose |
| --- | --- |
| `R/run_analysis.R` | Runs the core analysis |
| `config.example.R` | Example analysis settings |
| `samples.example.csv` | Example input table |
| `.gitignore` | Excludes local settings, data, and results |

## Inputs

1. Copy `config.example.R` to `config.R` and set species, QC thresholds, and output directory.
2. Copy `samples.example.csv` to `samples.csv`. Provide one row per sample with a unique `sample_id`, a 10x filtered H5 path, `batch`, and `condition`. The example paths are placeholders; put real input files under the ignored `data/` directory or use absolute paths in your private `samples.csv`.
3. Install R packages `Seurat`, `scDblFinder`, `SingleCellExperiment`, `harmony`, `SingleR`, `celldex`, `SummarizedExperiment`, and `ggplot2` using CRAN or Bioconductor as appropriate. Record package versions for any published analysis.

The sample table columns are `sample_id` (unique identifier), `input_h5` (10x filtered H5 matrix), `batch` (technical batch used by Harmony), and `condition` (experimental group used in plots). Relative paths are resolved from the directory containing `config.R`. Set `mitochondrial_pattern` to match the gene symbols in your data, such as `^mt-` for mouse or `^MT-` for human. To use a local SingleR reference, set `reference_rds` and `reference_label` in the configuration; otherwise `celldex` retrieves a species-specific reference.

## Run

From this directory, run:

```sh
Rscript R/run_analysis.R config.R
```

The script writes RDS objects, CSV tables, and PNG plots under `results/`. Check `results/qc_summary.csv` and `results/plots/qc_*.png` before interpreting clusters or markers. `clustered.rds` contains the clustered object; `annotated.rds` adds SingleR labels. `cell_metadata.csv`, `cluster_markers.csv`, and `cell_composition.csv` are summary tables. UMAP and composition plots are in `results/plots/`. To recluster selected populations, set `subcluster_groups` in `config.R` to lists of SingleR cluster labels; objects and plots then appear in `results/subclusters/`. Gene naming and reference choice must match the species. Filtering thresholds, clustering resolution, and automatic labels require review for each dataset.

## Sharing

Keep `samples.csv`, `config.R`, sequencing files, generated RDS objects, and results out of the public repository. Commit the example files and code only. Review staged files for private paths and sample identifiers. The R code passed syntax checks and isolated API checks; the complete workflow has not been run on study data. Choose and add a license before offering this code for reuse.
