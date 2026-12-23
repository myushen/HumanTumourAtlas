# =============================================================================
# Download HTAN scRNA-seq Files from Synapse — Center by Center
# =============================================================================
#
# Reads the universal files_metadata, filters to the requested centers, and
# downloads each file to a center-specific directory on scratch:
#
#   synapse_data/htan_bu/counts/    ← HTAN BU  (HTA3)
#   synapse_data/htan_msk/counts/   ← HTAN MSK (HTA8)
#
# Files downloaded per center:
#   BU  — L3 rawCount CSVs (count matrices) + L4 cluster-ID CSVs (cell index)
#   MSK — L4 h5ad only (contains raw counts + QC-filtered cells)
#
# Run this script first; then run 6_parse_center_by_center.R.
#
# Requires SYNAPSE_TOKEN in ~/.Renviron:
#   SYNAPSE_TOKEN="your_personal_access_token"
# =============================================================================

library(targets)
library(dplyr)
library(stringr)

# ── Config ────────────────────────────────────────────────────────────────────
files_meta_path  <- "inst/extdata/files_metadata_scRNAseq_synapse_level3_4.tsv"
synapse_base_dir <- "/vast/scratch/users/shen.m/synapse_data"

store_download <- "~/scratch/htan/bu_msk_download_target_store"
# ─────────────────────────────────────────────────────────────────────────────

tar_script({
  
  library(targets)
  library(tarchetypes)
  library(dplyr)
  library(stringr)
  if (!requireNamespace("synapser", quietly = TRUE)) {
    install.packages("synapser", repos = c("http://ran.synapse.org", "https://cloud.r-project.org"))
  } # https://github.com/Sage-Bionetworks/synapser/issues/347
  library(crew)
  library(crew.cluster)
  
  FILES_META_PATH  <- "inst/extdata/files_metadata_scRNAseq_synapse_level3_4.tsv"
  SYNAPSE_BASE_DIR <- "/vast/scratch/users/shen.m/synapse_data"
  
  # ── SLURM controllers ─────────────────────────────────────────────────────
  # Downloads are I/O-bound and lightweight; a single small tier suffices.
  elastic_5 <- crew_controller_slurm(
    name        = "elastic_5",
    workers     = 300,
    crashes_max = 2,
    seconds_idle = 30,
    options_cluster = crew_options_slurm(
      memory_gigabytes_required = 5,
      cpus_per_task             = 1,
      time_minutes              = 60 * 4
    )
  )
  
  tar_option_set(
    memory                  = "transient",
    garbage_collection      = 100,
    storage                 = "worker",
    retrieval               = "worker",
    error                   = "continue",
    cue                     = tar_cue(mode = "never"),  # skip completed downloads
    format                  = "qs",
    workspace_on_error      = TRUE,
    controller              = elastic_5,
    trust_object_timestamps = TRUE,
    resources = tar_resources(crew = tar_resources_crew(controller = "elastic_5"))
  )
  
  # ── Helpers ───────────────────────────────────────────────────────────────
  center_dir <- function(atlas_name) tolower(gsub(" ", "_", atlas_name))
  
  download_synapse_file <- function(synapse_id, save_dir) {
    if (!dir.exists(save_dir)) dir.create(save_dir, recursive = TRUE)
    synLogin(authToken = Sys.getenv("SYNAPSE_TOKEN"))
    synGet(entity = synapse_id, downloadLocation = save_dir)
    file.path(save_dir, synGet(entity = synapse_id, downloadFile = FALSE)$name)
  }
  
  # ══════════════════════════════════════════════════════════════════════════
  list(
    
    # Shared: read metadata once, compute center-specific local paths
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
    
    # ── HTAN BU (HTA3) ────────────────────────────────────────────────────
    # L3 rawCount CSVs: count matrices, one per biospecimen
    # L4 cluster-ID CSVs: NAME + SampleID columns → cell-barcode index
    
    tar_target(
      bu_synapse_ids,
      file_metadata |>
        filter(Atlas.Name == "HTAN BU") |>
        filter(
          (Level == "Level 3" & str_detect(Filename_basename, "(?i)rawCount|raw_count")) |
            Level == "Level 4"
        ) |>
        pull(Synapse.Id) |>
        unique(),
      deployment = "main"
    ),
    
    tar_target(
      bu_download,
      download_synapse_file(bu_synapse_ids,
                            file.path(SYNAPSE_BASE_DIR, "htan_bu", "counts")),
      pattern  = map(bu_synapse_ids),
      packages = c("synapser")
    ),
    
    # ── HTAN MSK (HTA8) ───────────────────────────────────────────────────
    # L4 h5ad only — contains raw counts + QC-filtered cells for all cohorts
    
    tar_target(
      msk_synapse_ids,
      file_metadata |>
        filter(Atlas.Name == "HTAN MSK") |>
        pull(Synapse.Id) |>
        unique(),
      deployment = "main"
    ),
    
    tar_target(
      msk_download,
      download_synapse_file(msk_synapse_ids,
                            file.path(SYNAPSE_BASE_DIR, "htan_msk", "counts")),
      pattern  = map(msk_synapse_ids),
      packages = c("synapser")
    )
    
  )
  
}, script = paste0(store_download, "_target_script.R"), ask = FALSE)


job::job({
  tar_make(
    script   = paste0(store_download, "_target_script.R"),
    store    = store_download,
    reporter = "summary"
  )
})


# =============================================================================
# Diagnostics (run interactively)
# =============================================================================

tar_progress_branches(store = store_download)

tar_read(bu_synapse_ids,  store = store_download) |> length()
tar_read(msk_synapse_ids, store = store_download) |> length()

# Verify files landed on disk
list.files("/vast/scratch/users/shen.m/synapse_data/htan_bu/counts")  |> length()
list.files("/vast/scratch/users/shen.m/synapse_data/htan_msk/counts") |> length()
