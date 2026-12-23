# =============================================================================
# Generate Cell-Level and Sample-Level Metadata — BU + MSK (v0.4.0)
# =============================================================================
#
# Counterpart to 3_HTA_generate_cell_and_sample_donor_metadata.R, adapted for
# the center-by-center pipeline (scripts 5 + 6) and the universal metadata TSVs.
#
# Upstream dependencies:
#   Script 6  → h5ad files in output_dir  (one per HTAN biospecimen)
#   Script 5  → MSK synapse h5ads in synapse_data/htan_msk/counts/
#             → MSK sample-ID map at  htan_msk/counts/adata_sample_id_htan_id_map.csv
#
# Main steps:
#   1. Cell-level metadata (targets):
#      - get_h5ad_cell_metadata  : extract colData from each processed h5ad
#      - get_synapse_h5ad_cell_type : extract cell_type_* from original MSK h5ads
#   2. Interactive post-processing:
#      - Join cell index map (from bu_msk_parse_target_store) to get barcodes
#      - Join MSK cell types onto cell metadata
#      - Collapse to a single cell_type column
#   3. Sample/donor metadata:
#      - Build from universal inst/extdata TSVs, filtered to BU + MSK
#   4. Combine and save hta_metadata.0.4.0.parquet
#
# Output:
#   /vast/scratch/users/shen.m/htan/hta_bu_msk_cell_metadata.parquet
#   /vast/scratch/users/shen.m/htan/hta_bu_msk_sample_metadata.parquet
#   /vast/scratch/users/shen.m/htan/hta_metadata.0.4.0.parquet
# =============================================================================

library(targets)
library(dplyr)
library(duckdb)
library(stringr)

# ── Paths ─────────────────────────────────────────────────────────────────────
h5ad_dir         <- "/vast/scratch/users/shen.m/htan/hta_2025/0.4.0/counts/"
msk_synapse_dir  <- "/vast/scratch/users/shen.m/synapse_data/htan_msk/counts/"
msk_map_id_path  <- "/vast/scratch/users/shen.m/synapse_data/htan_msk/counts/adata_sample_id_htan_id_map.csv"
save_directory   <- "/vast/scratch/users/shen.m/htan/"

files_meta_path   <- "inst/extdata/files_metadata_scRNAseq_synapse_level3_4.tsv"
samples_meta_path <- "inst/extdata/samples_metadata_scRNAseq_synapse_level3_4.tsv"
donors_meta_path  <- "inst/extdata/donors_metadata_scRNAseq_synapse_level3_4.tsv"

store_parse    <- "~/scratch/htan/bu_msk_parse_target_store"
store_cell_meta <- "/vast/scratch/users/shen.m/htan/bu_msk_cell_metadata_target_store"
# ─────────────────────────────────────────────────────────────────────────────


# =============================================================================
# Part 1 — Extract cell-level metadata via targets
# =============================================================================

tar_script({
  library(dplyr)
  library(purrr)
  library(stringr)
  library(tibble)
  library(tidyr)
  library(SingleCellExperiment)
  library(SummarizedExperiment)
  library(zellkonverter)
  library(targets)
  library(crew)
  library(crew.cluster)
  library(tidySingleCellExperiment)
  
  new_elastic <- function(name, mem_gb, time_min, workers, crashes_max,
                          cpus_per_task = 1, backup = NULL) {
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
  
  elastic_160       <- new_elastic("elastic_160",      160, 60 * 24, 8,   2, cpus_per_task = 2)
  elastic_80        <- new_elastic("elastic_80",        80, 60 * 4,  24,  1, backup = elastic_160)
  elastic_40        <- new_elastic("elastic_40",        40, 60 * 4,  32,  1, backup = elastic_80)
  elastic_20        <- new_elastic("elastic_20",        20, 60 * 4,  48,  1, backup = elastic_40)
  elastic_10        <- new_elastic("elastic_10",        10, 60 * 4,  150, 2, backup = elastic_20)
  elastic_5_minimal <- new_elastic("elastic_5_minimal",  5, 60 * 4,  300, 2, backup = elastic_10)
  
  controllers <- crew_controller_group(
    elastic_5_minimal, elastic_10, elastic_20, elastic_40, elastic_80, elastic_160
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
    resources = tar_resources(
      crew = tar_resources_crew(controller = "elastic_5_minimal")
    )
  )
  
  # Extract colData only from a processed h5ad — memory efficient
  get_h5ad_cell_metadata <- function(h5ad_file) {
    sce <- zellkonverter::readH5AD(
      file     = h5ad_file,
      reader   = "R",
      use_hdf5 = TRUE,
      obs      = TRUE,
      var      = FALSE,
      raw      = FALSE,
      layers   = FALSE
    )
    colData(sce) |>
      as.data.frame() |>
      tibble::rownames_to_column("cell_id") |>
      tibble::as_tibble() |>
      mutate(
        file_id_cellNexus_single_cell = paste0(sample_id, ".h5ad"),
        file_id_cellNexus_pseudobulk  = file_id_cellNexus_single_cell
      ) |>
      dplyr::select(
        cell_id, sample_id,
        file_id_cellNexus_single_cell, file_id_cellNexus_pseudobulk,
        dplyr::contains("cell_type")
      )
  }
  
  # Extract cell_type_* columns from original MSK synapse h5ads
  get_synapse_h5ad_cell_type <- function(h5ad_file) {
    map_id <- read.csv(
      "/vast/scratch/users/shen.m/synapse_data/htan_msk/counts/adata_sample_id_htan_id_map.csv"
    )
    
    sce <- zellkonverter::readH5AD(
      file     = h5ad_file,
      reader   = "R",
      use_hdf5 = TRUE,
      obs      = TRUE,
      var      = FALSE,
      raw      = FALSE,
      layers   = FALSE
    )
    
    # h5ads without a `patient` column carry no useful metadata
    if (!"patient" %in% colnames(as.data.frame(colData(sce))))
      return(NULL)
    
    wanted <- grep("patient|cell_type", colnames(colData(sce)), value = TRUE)
    colData(sce) <- colData(sce)[, wanted, drop = FALSE]
    
    sce <- sce |>
      tidyr::separate(".cell",
                      c("sample", "barcode"),
                      sep      = "_(?=[^_]+$)",
                      remove   = FALSE) |>
      dplyr::left_join(map_id, by = "sample") |>
      dplyr::rename(sample_id = sample_HTAN_ID)
    
    colData(sce) |>
      as.data.frame() |>
      tibble::rownames_to_column("cell_id") |>
      tibble::as_tibble() |>
      mutate(
        file_id_cellNexus_single_cell = paste0(sample_id, ".h5ad"),
        file_id_cellNexus_pseudobulk  = file_id_cellNexus_single_cell
      ) |>
      dplyr::select(
        cell_id, sample_id,
        file_id_cellNexus_single_cell, file_id_cellNexus_pseudobulk,
        dplyr::contains("cell_type")
      )
  }
  
  list(
    # Processed h5ads produced by script 6
    tar_target(
      h5ad_files,
      list.files(
        "/vast/scratch/users/shen.m/htan/hta_2025/0.4.0/counts/",
        pattern    = "\\.h5ad$",
        full.names = TRUE
      )
    ),
    
    # Original MSK synapse h5ads (for cell type annotations)
    tar_target(
      synapse_h5ad,
      list.files(
        "/vast/scratch/users/shen.m/synapse_data/htan_msk/counts/",
        pattern    = "\\.h5ad$",
        full.names = TRUE
      )
    ),
    
    tar_target(
      cell_data_list,
      get_h5ad_cell_metadata(h5ad_files),
      pattern = map(h5ad_files)
    ),
    
    tar_target(
      synapse_h5ad_cell_type_df,
      get_synapse_h5ad_cell_type(synapse_h5ad),
      pattern = map(synapse_h5ad)
    )
  )
  
}, script = paste0(store_cell_meta, "_target_script.R"), ask = FALSE)


job::job({
  tar_make(
    script   = paste0(store_cell_meta, "_target_script.R"),
    store    = store_cell_meta,
    reporter = "summary"
  )
})


# =============================================================================
# Part 2 — Post-processing (interactive, run after targets complete)
# =============================================================================

# ── 2a. Cell metadata from processed h5ads ───────────────────────────────────
cell_metadata <- tar_read(cell_data_list, store = store_cell_meta) |>
  bind_rows() |>
  mutate(cell_id = as.numeric(cell_id))

# ── 2b. MSK cell types from synapse h5ads — deduplicate ──────────────────────
synapse_h5ad_cell_type_df <- tar_read(synapse_h5ad_cell_type_df,
                                      store = store_cell_meta) |>
  #bind_rows() |>
  filter(!is.na(sample_id)) |>
  add_count(cell_id, name = "cell_count") %>% 
  {
    df <- .
    unique_cell <- df |> filter(cell_count == 1)
    duplicated_cell <- df |>
      filter(cell_count > 1) |>
      group_by(cell_id, sample_id,
               file_id_cellNexus_single_cell, file_id_cellNexus_pseudobulk) |>
      summarize(across(everything(), ~ dplyr::first(na.omit(.x))),
                .groups = "drop")
    bind_rows(unique_cell, duplicated_cell)
  }

# ── 2c. Cell-index map (barcode ↔ numeric cell_id) ───────────────────────────
bu_index <- tar_read(bu_cell_index_df, store = store_parse) |>
  dplyr::rename(.cell = NAME, sample_id = SampleID)

msk_index <- tar_read(msk_cell_index_df, store = store_parse) |>
  dplyr::select(.cell, sample_id, cell_index)

cell_index_map <- bind_rows(bu_index, msk_index) |>
  mutate(cell_index = as.numeric(cell_index))

# ── 2d. Attach barcodes to cell metadata ─────────────────────────────────────
cell_metadata <- cell_metadata |>
  left_join(cell_index_map, by = c("cell_id" = "cell_index", "sample_id"))

# ── 2e. Join MSK cell types, collapse to single cell_type column ─────────────
cell_metadata <- cell_metadata |>
  left_join(
    synapse_h5ad_cell_type_df |> filter(!is.na(sample_id)),
    by = c(".cell" = "cell_id", "sample_id",
           "file_id_cellNexus_single_cell", "file_id_cellNexus_pseudobulk")
  ) |>
  select(-.cell) |>
  mutate(
    cell_type = case_when(
      !is.na(cell_type_cluster)      ~ cell_type_cluster,
      !is.na(cell_type_fine)         ~ cell_type_fine,
      !is.na(cell_type_coarse_final) ~ cell_type_coarse_final
    )
  ) |>
  select(-any_of(c(
    "cell_type_fine", "cell_type_general", "cell_type_med",
    "cell_type_broad", "cell_type_final", "cell_type_coarse_final",
    "cell_type_medium_final", "cell_type_cluster", "cell_type_coarse",
    "cell_count"
  )))

arrow::write_parquet(
  cell_metadata,
  file.path(save_directory, "hta_bu_msk_cell_metadata.parquet")
)


# =============================================================================
# Part 3 — Sample and donor metadata
# =============================================================================

file_metadata <- read.csv(
  files_meta_path,
  sep        = "\t",
  na.strings = c("NA", ""),
  header     = TRUE
) |>
  as_tibble() |>
  filter(Atlas.Name %in% c("HTAN BU", "HTAN MSK")) |>
  mutate(Filename_basename = basename(Filename)) |>
  
  # Expand comma-separated Biospecimen (affects MSK L4 rows)
  tidyr::separate_rows(Biospecimen, sep = ",\\s*", convert = FALSE) |>
  
  # sample_id = Biospecimen for both BU and MSK
  mutate(
    sample_id = Biospecimen,
    file_id_cellNexus_single_cell = paste0(sample_id, ".h5ad"),
    file_id_cellNexus_pseudobulk  = file_id_cellNexus_single_cell
  ) |>
  distinct(sample_id, Biospecimen, Assay, Organ, Atlas.Name, Atlasid,
           file_id_cellNexus_single_cell, file_id_cellNexus_pseudobulk)

sample_metadata <- read.csv(
  samples_meta_path,
  sep        = "\t",
  na.strings = c("NA", ""),
  header     = TRUE
) |>
  select(where(~ !all(is.na(.))))

donors_metadata <- read.csv(
  donors_meta_path,
  sep        = "\t",
  na.strings = c("NA", ""),
  header     = TRUE
) |>
  select(where(~ !all(is.na(.))))

# file → sample → donor
sample_metadata <- file_metadata |>
  left_join(
    sample_metadata,
    by = c("Biospecimen" = "HTAN.Biospecimen.ID", "Atlas.Name")
  ) |>
  left_join(
    donors_metadata,
    by = c("Participant.ID" = "HTAN.Participant.ID", "Atlas.Name",
           "Atlas.ID", "Level")
  ) |>
  dplyr::rename(
    donor_id          = Participant.ID,
    diagnosis_age     = Age.at.Diagnosis..years.,
    center            = Atlas.Name,
    center_id         = Atlas.ID,
    sex               = Gender,
    tissue            = Organ,
    url               = Protocol.Link,
    primary_diagnosis = Primary.Diagnosis,
    assay             = Assay
  ) |>
  mutate(
    self_reported_ethnicity = ifelse(
      !is.na(Race) & !is.na(Ethnicity),
      paste(Race, Ethnicity, sep = "___"),
      "unknown"
    ),
    sex      = tolower(sex),
    age_days = diagnosis_age * 365,
    tissue   = tolower(tissue),
    sex      = ifelse(is.na(sex),   "unknown",   sex),
    assay    = ifelse(is.na(assay), "scRNA-seq", assay)
  ) |>
  select(-any_of(c("Synapse.ID.x", "Synapse.ID.y")))

sample_metadata |> distinct(sample_id) |> count()

arrow::write_parquet(
  sample_metadata,
  file.path(save_directory, "hta_bu_msk_sample_metadata.parquet")
)


# =============================================================================
# Part 4 — Combine and save final parquet
# =============================================================================

con <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")

cell_tbl <- dplyr::tbl(
  con,
  dplyr::sql(glue::glue(
    "SELECT * FROM read_parquet('{save_directory}hta_bu_msk_cell_metadata.parquet')"
  ))
)

sample_tbl <- dplyr::tbl(
  con,
  dplyr::sql(glue::glue(
    "SELECT * FROM read_parquet('{save_directory}hta_bu_msk_sample_metadata.parquet')"
  ))
)

cell_sample_metadata <- cell_tbl |>
  left_join(
    sample_tbl,
    by = c("sample_id", "file_id_cellNexus_single_cell", "file_id_cellNexus_pseudobulk"),
    copy = TRUE
  ) |>
  mutate(
    self_reported_ethnicity = ifelse(is.na(self_reported_ethnicity),
                                     "unknown", self_reported_ethnicity),
    sex   = ifelse(is.na(sex),   "unknown",   sex),
    assay = ifelse(is.na(assay), "scRNA-seq", assay),
    atlas_id = "hta_2025/0.4.0"
  )

duckdb_write_parquet <- function(.tbl_sql, path, con) {
  sql_tbl  <- dbplyr::sql_render(.tbl_sql)
  sql_call <- glue::glue("
    COPY ({sql_tbl})
    TO '{path}'
    (COMPRESSION ZSTD, COMPRESSION_LEVEL 15)
  ")
  DBI::dbExecute(con, sql_call)
}

duckdb_write_parquet(
  cell_sample_metadata,
  path = file.path(save_directory, "hta_metadata.0.4.0.parquet"),
  con  = con
)

DBI::dbDisconnect(con, shutdown = TRUE)


# =============================================================================
# Testing with cellNexus
# =============================================================================

library(cellNexus)
library(testthat)
library(tidySingleCellExperiment)

test_that("get_metadata + get_single_cell_experiment return valid SCE", {
  
  save_dir <- tempdir()
  
  ids <- c(
    "HTA3_8001_1002.h5ad",  # BU sample
    "HTA8_1024_001101.h5ad"      # MSK sample
  )
  
  con_test <- DBI::dbConnect(duckdb::duckdb(), dbdir = ":memory:")
  test_data <- dplyr::tbl(
    con_test,
    dplyr::sql(glue::glue(
      "SELECT * FROM read_parquet('{save_directory}hta_metadata.0.4.0.parquet')"
    ))
  ) |>
    dplyr::filter(file_id_cellNexus_single_cell %in% ids) |>
    dplyr::collect()
  DBI::dbDisconnect(con_test, shutdown = TRUE)
  
  arrow::write_parquet(test_data, file.path(save_dir, "test_metadata.parquet"))
  
  sce <- cellNexus::get_metadata(
    local_metadata = file.path(save_dir, "test_metadata.parquet"),
  ) |>
    dplyr::filter(file_id_cellNexus_single_cell %in% ids) |>
    cellNexus::get_single_cell_experiment(repository = NULL,
                                          cache_directory = "/vast/scratch/users/shen.m/htan/")
  
  expect_s4_class(sce, "SingleCellExperiment")
  expect_true(ncol(sce) > 0)
  expect_true(nrow(sce) > 0)
  expect_true("assay" %in% colnames(colData(sce)))
})

# upload hta_metadata.0.4.0.parquet to Nectar cellNexus-metadata/hta_metadata.0.4.0.parquet
