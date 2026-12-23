# =============================================================================
# Parse HTAN scRNA-seq Data — Center by Center
# =============================================================================
#
# Reads files already downloaded by 5_download_synapse_center_by_center.R and
# parses them using the center-specific parsers in 0_center_parser_registry.R.
# Saves one h5ad per HTAN biospecimen ID to output_dir.
#
# Centers:
#   HTAN BU  (HTA3) — L3 rawCount CSV (counts) + L4 cluster-ID CSV (cell index)
#   HTAN MSK (HTA8) — L4 h5ad (raw counts + QC-filtered cells)
#
# MSK sample-ID mapping (msk_map_id_path):
#   Glasner cohort: cell-name prefix IS the HTAN biospecimen ID → set NULL to
#                   auto-derive an identity map from files_metadata.
#   Chan / Bhatt cohorts: cell prefix is an internal MSK patient ID.
#                   Supply a CSV with columns `sample` and `sample_HTAN_ID`
#                   that covers all cohorts (the old adata_sample_id_htan_id_map.csv).
# =============================================================================

library(targets)
library(dplyr)
library(stringr)

# ── Config ────────────────────────────────────────────────────────────────────
files_meta_path  <- "inst/extdata/files_metadata_scRNAseq_synapse_level3_4.tsv"
synapse_base_dir <- "/vast/scratch/users/shen.m/synapse_data"
output_dir       <- "/vast/scratch/users/shen.m/htan/hta_2025/0.4.0/counts/"

# Set to NULL  → auto-derive identity map (Glasner cohort only)
# Set to path  → use full multi-cohort CSV, e.g.:
#   "/vast/scratch/users/shen.m/synapse_data/htan_msk/counts/sample_id_htan_id_map.csv"

store_parse <- "~/scratch/htan/bu_msk_parse_target_store"
# ─────────────────────────────────────────────────────────────────────────────

tar_script({
  
  library(targets)
  library(tarchetypes)
  library(tidyverse)
  library(SingleCellExperiment)
  library(zellkonverter)
  library(crew)
  library(crew.cluster)
  
  source("dev/0_center_parser_registry.R")
  
  FILES_META_PATH  <-  "inst/extdata/files_metadata_scRNAseq_synapse_level3_4.tsv"
  SYNAPSE_BASE_DIR <- "/vast/scratch/users/shen.m/synapse_data"
  OUTPUT_DIR       <- "/vast/scratch/users/shen.m/htan/hta_2025/0.4.0/counts/"
  MSK_MAP_ID_PATH  <-  "/vast/scratch/users/shen.m/synapse_data/htan_msk/counts/adata_sample_id_htan_id_map.csv"
  
  # ── SLURM controllers (small → large with fallback) ──────────────────────
  new_elastic <- function(name, mem_gb, time_min, workers,
                          crashes_max, cpus_per_task = 1, backup = NULL) {
    crew_controller_slurm(
      name            = name,
      workers         = workers,
      crashes_max     = crashes_max,
      seconds_idle    = 30,
      options_cluster = crew_options_slurm(
        memory_gigabytes_required = mem_gb,
        cpus_per_task             = cpus_per_task,
        time_minutes              = time_min
      ),
      backup = backup
    )
  }
  
  elastic_160 <- new_elastic("elastic_160", 160, 60 * 24, 8,   2, cpus_per_task = 2)
  elastic_80  <- new_elastic("elastic_80",   80, 60 * 4,  24,  1, backup = elastic_160)
  elastic_40  <- new_elastic("elastic_40",   40, 60 * 4,  32,  1, backup = elastic_80)
  elastic_20  <- new_elastic("elastic_20",   20, 60 * 4,  48,  1, backup = elastic_40)
  elastic_10  <- new_elastic("elastic_10",   10, 60 * 4,  150, 2, backup = elastic_20)
  elastic_5   <- new_elastic("elastic_5",     5, 60 * 4,  300, 2, backup = elastic_10)
  
  controllers <- crew_controller_group(
    elastic_5, elastic_10, elastic_20, elastic_40, elastic_80, elastic_160
  )
  
  tar_option_set(
    memory                  = "transient",
    garbage_collection      = 100,
    storage                 = "worker",
    retrieval               = "worker",
    error                   = "continue",
    cue                     = tar_cue(mode = "thorough"),
    format                  = "qs",
    workspace_on_error      = TRUE,
    controller              = controllers,
    trust_object_timestamps = TRUE,
    resources = tar_resources(crew = tar_resources_crew(controller = "elastic_5"))
  )
  
  # ── Helper: "HTAN BU" → "htan_bu" ────────────────────────────────────────
  center_dir <- function(atlas_name) tolower(gsub(" ", "_", atlas_name))
  
  # ══════════════════════════════════════════════════════════════════════════
  list(
    
    # Shared: reconstruct file metadata with local full_path
    # (Must use the same synapse_base_dir as the download script so paths match)
    tar_target(
      file_metadata,
      read.csv(FILES_META_PATH, sep = "\t", na.strings = c("NA", ""),
               header = TRUE) |>
        as_tibble() |>
        filter(Atlas.Name %in% c("HTAN BU", "HTAN MSK")) |>
        mutate(
          Filename_basename = basename(Filename),
          full_path = file.path(
            SYNAPSE_BASE_DIR,
            center_dir(Atlas.Name),
            "counts",
            Filename_basename
          )
        ),
      deployment = "main"
    ),
    
    # ══════════════════════════════════════════════════════════════════════
    # HTAN BU  (HTA3)
    # ══════════════════════════════════════════════════════════════════════
    
    # Cell index: read all L4 cluster-ID CSVs, build NAME → cell_index map
    tar_target(
      bu_cell_index_df,
      {
        l4_paths <- file_metadata |>
          filter(Atlas.Name == "HTAN BU", Level == "Level 4") |>
          pull(full_path)
        build_bu_cell_index(l4_paths)
      },
      packages = c("dplyr", "purrr")
    ),
    
    # Count matrices: one rawCount CSV per biospecimen
    tar_target(
      bu_metadata,
      file_metadata |>
        filter(Atlas.Name == "HTAN BU", Level == "Level 3") |>
        filter(str_detect(Filename_basename, "(?i)rawCount|raw_count")) |>
        select(full_path, sample_id = Biospecimen)
    ),
    
    tar_target(
      bu_metadata_grouped,
      bu_metadata |> group_by(sample_id) |> tar_group(),
      iteration = "group"
    ),
    
    tar_target(
      bu_sce,
      {
        row <- bu_metadata_grouped
        cid <- bu_cell_index_df |>
          filter(SampleID == row$sample_id[1]) |>
          select(NAME, cell_index)
        parse_BU(row$full_path[1], row$sample_id[1], cid)
      },
      pattern   = map(bu_metadata_grouped),
      iteration = "list",
      packages  = c("SingleCellExperiment", "dplyr", "tibble"),
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_20"))
    ),
    
    tar_target(
      save_bu,
      {
        if (is.null(bu_sce)) return(NULL)
        save_h5ad(unique(colData(bu_sce)$sample_id), bu_sce, OUTPUT_DIR)
      },
      pattern  = map(bu_sce),
      packages = c("zellkonverter")
    )
    ,

    # ══════════════════════════════════════════════════════════════════════
    # HTAN MSK  (HTA8)
    # ══════════════════════════════════════════════════════════════════════
    # Discover which h5ad file each sample_id lives in
    tar_target(
      msk_h5ad_metadata,
      {
        
        h5ad_list <- list.files(file.path(SYNAPSE_BASE_DIR, "htan_msk", "counts"), pattern = ".h5ad", full.name = TRUE) |> 
          map(~ {
            data = zellkonverter::readH5AD(.x, reader= "R", use_hdf5 = T)
            data$full_path = .x
            data
          }, .progress = T)
        
        map_id <- read.csv(MSK_MAP_ID_PATH)
        
        h5ad_metadata <- h5ad_list |> map( ~ colData(.x) |> as.data.frame() |> rownames_to_column(".cell"), .progress = T) |> 
          bind_rows() |> as_tibble() |> tidyr::separate(".cell", c("sample", "barcode"), sep = "_(?=[^_]+$)",  remove=FALSE) |>
          left_join(map_id, by = "sample", copy=TRUE) |> 
          dplyr::rename(sample_id = sample_HTAN_ID) |> 
          filter(!is.na(sample_id)) |> 
          separate_rows(sample_id, sep = ";") |>
          distinct(sample_id, full_path) |> 
          add_count(sample_id)
        
        h5ad_metadata
        },
      packages = c("dplyr", "purrr", "tidyr", "zellkonverter",
                   "SummarizedExperiment", "tibble"),
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_40"))
    ),

    # Global cell index: numeric cell_index per sample_id
    tar_target(
      msk_cell_index_df,
      {
        map_id     <- read.csv(MSK_MAP_ID_PATH)
        h5ad_files <- list.files(file.path(SYNAPSE_BASE_DIR, "htan_msk", "counts"), pattern = ".h5ad", full.name = TRUE)

        purrr::map_dfr(h5ad_files, \(f) {
          data <- zellkonverter::readH5AD(f, reader = "R", use_hdf5 = TRUE)
          colData(data) |>
            as.data.frame() |>
            tibble::rownames_to_column(".cell") |>
            tidyr::separate(".cell", c("sample", "barcode"),
                            sep = "_(?=[^_]+$)", remove = FALSE) |>
            dplyr::left_join(map_id, by = "sample") |>
            dplyr::rename(sample_id = sample_HTAN_ID) |>
            dplyr::filter(!is.na(sample_id)) |>
            tidyr::separate_rows(sample_id, sep = ";") |>
            dplyr::mutate(full_path = f)
        }) |>
          dplyr::group_by(sample_id) |>
          dplyr::mutate(cell_index = dplyr::row_number()) |>
          dplyr::ungroup() |>
          dplyr::select(sample_id, full_path, .cell, cell_index)
      },
      packages = c("dplyr", "purrr", "tidyr", "zellkonverter",
                   "SummarizedExperiment", "tibble"),
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_40"))
    ),

    tar_target(
      msk_metadata_grouped,
      msk_h5ad_metadata |>
        group_by(sample_id, full_path) |>
        tar_group(),
      iteration = "group"
    ),

    tar_target(
      msk_sce_per_file,
      parse_MSK(
        msk_metadata_grouped$full_path,
        msk_metadata_grouped$sample_id,
        msk_cell_index_df |>
          filter(sample_id == msk_metadata_grouped$sample_id,
                 full_path  == msk_metadata_grouped$full_path) |>
          select(sample_id, .cell, cell_index),
        MSK_MAP_ID_PATH
      ),
      pattern   = map(msk_metadata_grouped),
      iteration = "list",
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_10")),
      packages  = c("SingleCellExperiment", "zellkonverter", "dplyr", "tidyr",
                    "tibble", "tidySingleCellExperiment")
    ),

    # Collect per-file SCEs into a tibble keyed by sample_id
    tar_target(
      msk_sce_tbl,
      {
        if (is.null(msk_sce_per_file)) return(NULL)
        tibble::tibble(
          sample_id = unique(colData(msk_sce_per_file)$sample_id),
          sce       = list(msk_sce_per_file)
        )
      },
      pattern   = map(msk_sce_per_file),
      iteration = "list"
    ),

    # Group by sample_id to merge SCEs that span multiple h5ad files
    tar_target(
      msk_sce_by_sample,
      dplyr::bind_rows(msk_sce_tbl) |>
        group_by(sample_id) |>
        tar_group(),
      iteration = "group"
    ),

    tar_target(
      msk_sce_merged,
      {
        xs           <- msk_sce_by_sample$sce
        common_genes <- Reduce(intersect, purrr::map(xs, rownames))
        xs           <- purrr::map(xs, \(s) {
          s <- s[common_genes, ]
          SingleCellExperiment(
            assays  = list(counts = assay(s, "counts")),
            colData = colData(s),
            rowData = S4Vectors::DataFrame(row.names = common_genes)
          )
        })
        do.call(cbind, xs)
      },
      pattern   = map(msk_sce_by_sample),
      iteration = "list",
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_10"))
    ),

    tar_target(
      save_msk,
      save_h5ad(msk_sce_by_sample$sample_id[1], msk_sce_merged, OUTPUT_DIR),
      pattern  = map(msk_sce_by_sample, msk_sce_merged),
      resources = tar_resources(crew = tar_resources_crew(controller = "elastic_10")),
      packages = c("zellkonverter")
    )

  )
  
}, script = paste0(store_parse, "_target_script.R"), ask = FALSE)


job::job({
  tar_make(
    script   = paste0(store_parse, "_target_script.R"),
    store    = store_parse,
    reporter = "summary"
  )
})

tar_workspace(msk_cell_index_df,  script   = paste0(store_parse, "_target_script.R"),
              store    = store_parse)

# =============================================================================
# Diagnostics (run interactively)
# =============================================================================

tar_progress_branches(store = store_parse) |>
  mutate(pending = branches - skipped - completed - errored)

# Inspect targets
tar_read(bu_cell_index_df,    store = store_parse) |> count(SampleID)
tar_read(msk_h5ad_metadata,   store = store_parse) |> count(full_path)

# Check saved h5ad output
list.files(output_dir, pattern = "\\.h5ad$") |> length()

# Debug a failed branch
# tar_workspace(<branch_name>, store = store_parse,
#               script = paste0(store_parse, "_target_script.R"))
