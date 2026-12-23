file_meta <- read.csv("inst/extdata/files_metadata_scRNAseq_synapse_level3_4.tsv", 
                      sep = "\t", na.strings = c("NA",""), header = TRUE) |> 
  as_tibble()

file_meta <- file_meta |> 
  separate_rows(Biospecimen, sep = ",\\s") |>
  filter(Biospecimen != "0 Biospecimens") |>
  mutate(
    Filename_basename = basename(Filename),
    full_path = file.path(downloaded_dir, Filename_basename)
  ) |>
  mutate(
    file_type = case_when(
      str_detect(Filename_basename, "_matrix\\.mtx\\.gz$")    ~ "mtx_path",
      str_detect(Filename_basename, "_features\\.tsv\\.gz$")  ~ "genes_path",
      str_detect(Filename_basename, "_barcodes\\.tsv\\.gz$")  ~ "barcodes_path",
      str_detect(Filename_basename, "_L4.tsv$") ~ "processed_file"
    ),
    channel_number = Filename_basename |>
      str_replace_all("ch(?=[0-9]+)", "channel") |>
      str_extract("channel[0-9]+")
  ) |> 
  group_split(Biospecimen) |>
  map_dfr(~ {
    subgroup <- .x
    if (nrow(subgroup) > 4) {
      subgroup <- subgroup |>
        mutate(sample_id = paste(Biospecimen, channel_number, sep = "___"))
    } else {
      subgroup <- subgroup |>
        mutate(sample_id = Biospecimen)
    }
    subgroup
  }) |>

  # Pilot testing only
  filter(Organ |> str_detect("lung|Lung")) |>
  
  filter(
    case_when(Atlas.Name == "HTAN MSK" ~ str_detect(Filename, "\\.h5ad"),
              Atlas.Name == "HTAN HTAPP" ~ Filename != "single_cell_RNAseq_level_4_lung/lung_HTA1_203_332102_ch1_L4.tsv",
              .default = TRUE)  
  ) |>
  distinct()

file_meta  |>
  filter(Atlas.Name == "HTAN Duke") |> 
  dplyr::count(Biospecimen)


file_meta |> distinct(Atlas.Name, sample_id ) |> dplyr::count(Atlas.Name)
file_meta |> distinct(Filename, sample_id)|> dplyr::count(sample_id)
  
