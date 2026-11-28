# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 01_data_preparation.R: settings, data import, linking of NULISA and clinical
# data, tear fluid normalisation, protein properties (UniProt, Human Protein Atlas).
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

# Settings -------------------------------------------------------------------

set.seed(42)

# Targets removed from all analyses (see Methods: no reliable standard curve in
# TF for CRP, APOE, KNG1; APOE4 is a binary carrier read-out) -> 124 targets
excluded_targets <- c("APOE4", "CRP", "APOE", "KNG1")

# Colours
col_fluid  <- c(TF = "#00AFBB", OTHER = "#00AFBB", CSF = "#E7B800",
                SERUM = "#FC4E08", PLASMA = "#C906AE")
col_purple <- "#5630F7"
col_orange <- "#FC4E08"

dir.create("figures", showWarnings = FALSE)
dir.create("tables",  showWarnings = FALSE)


# 1 DATA IMPORT ================================================================

data_dir <- "data"

Clinical_Data <- read_csv(file.path(data_dir, "Clinical_Data_external.csv"), show_col_types = FALSE) %>%
  mutate(Diagnosis = factor(Diagnosis),
         Sex  = factor(Sex, levels = c("Female", "Male")),
         CL   = factor(CL,  levels = c("No", "Yes")),
         across(c(Dx, Site, Eye_disease_cat, Eye_medication), factor),
         across(c(Eye_disease_binary, Eye_medication_binary), ~ factor(.x, levels = c("No", "Yes"))),
         Tears = factor(Tears, levels = c("reflex", "basal")))

NULISA_Data <- read_csv(file.path(data_dir, "NULISA_Data_external.csv"), show_col_types = FALSE)



# 2 DATA PREPARATION ===========================================================

## 2.1 Link NULISA data to clinical data ---------------------------------------
# The WL normalisation factor applies to TF samples only
NULISA_Data <- NULISA_Data %>%
  left_join(Clinical_Data %>% select(Patient, Diagnosis, RL_total, Normfactor, Tears),
            by = "Patient") %>%
  mutate(Normfactor = ifelse(SampleMatrixType == "OTHER", Normfactor, NA),
         Diagnosis  = droplevels(Diagnosis))

## 2.2 TF normalisation ----------------------------------------------------------
# Applied to TF only; other biofluids keep NPQ.
#   WL     : wetting length (normNPQ2)
#   median : median NPQ of all targets of the same TF sample (normNPQ_median)
#   volume : elution volume; strips were eluted in 100 µl and 25 µl were loaded,
#            as for all other sample types (normNPQ_volume2)
patient_medians <- NULISA_Data %>%
  filter(SampleMatrixType == "OTHER") %>%
  group_by(Patient) %>%
  summarise(medianNPQ = median(NPQ, na.rm = TRUE), .groups = "drop")

NULISA_Data <- NULISA_Data %>%
  left_join(patient_medians, by = "Patient") %>%
  mutate(normNPQ2        = log2((2^NPQ) * coalesce(Normfactor, 1)),
         normNPQ_median  = ifelse(SampleMatrixType == "OTHER", NPQ / medianNPQ, NPQ),
         normNPQ_volume2 = case_when(SampleMatrixType == "OTHER" ~
                                       log2((2^NPQ) * (100 + RL_total) * (1 / RL_total)),
                                     TRUE ~ NPQ))

# Detectability (% of samples above the plate-specific LOD) per target and
# biofluid, as provided in the data file
target_detectability_wide <- NULISA_Data %>%
  distinct(Target, ProteinName, SampleMatrixType, Detectability_percentage) %>%
  pivot_wider(names_from = SampleMatrixType, values_from = Detectability_percentage)


## 2.3 Protein properties ------------------------------------------------------
# Mass and amino acid sequence from UniProt; net charge at pH 7
# (Peptides::charge, as used for the published figures); secretion status from
# UniProt subcellular location and the Human Protein Atlas secretome.
#
# The UniProt queries were run once (code below, not run) and the results are
# provided as files, which need to be loaded:
#   data/UniProt_Data.csv                     one row per target (used below)
#   data/Uniprot_sequences.csv                sequences and mass per UniProt ID
#   data/Uniprot_subcellularlocalization.csv  subcellular location (reference)

UniProt_Data                    <- read.csv(file.path(data_dir, "UniProt_Data.csv"))
Uniprot_sequences               <- read.csv(file.path(data_dir, "Uniprot_sequences.csv"))
Uniprot_subcellularlocalization <- read.csv(file.path(data_dir, "Uniprot_subcellularlocalization.csv"))

### Code used to create the UniProt files (not run; requires internet) ----------
if (FALSE) {
  library(UniprotR)

  # Human Protein Atlas secretome (public; https://www.proteinatlas.org/humanproteome/secretome)
  Secretome <- read.delim(file.path(data_dir, "HPA_secretome.tsv"))

  UniProtTargets <- NULISA_Data %>%
    select(Target, UniProtID) %>%
    mutate(UniProtID = ifelse(Target == "UBB", "P0CG47", UniProtID)) %>%
    filter(Target != "IL12p70") %>%
    distinct()

  UniProtIDs <- as.list(UniProtTargets$UniProtID)

  uniprot_in_batches <- function(ids, fun, batch_size = 20) {
    batches <- split(ids, ceiling(seq_along(ids) / batch_size))
    results <- list()
    for (batch in batches) {
      res <- tryCatch(fun(batch), error = function(e) {
        message("Error occurred: ", e$message)
        NULL
      })
      if (!is.null(res)) results <- append(results, list(res))
      Sys.sleep(1)
    }
    do.call(rbind, results)
  }

  ### Mass and net charge
  Uniprot_sequences <- uniprot_in_batches(UniProtIDs, GetSequences)
  Uniprot_sequences$NetCharge <- unname(sapply(Uniprot_sequences$Sequence, Peptides::charge, pH = 7.0))

  ### Subcellular location and secretome
  Uniprot_subcellularlocalization <- uniprot_in_batches(UniProtIDs, GetSubcellular_location) %>%
    rownames_to_column(var = "UniProtID") %>%
    mutate(CleanedLocation = Subcellular.location..CC. %>%
             gsub("SUBCELLULAR LOCATION: ", "", .) %>%
             gsub("\\{[^}]*\\}", "", .) %>%
             gsub("\\([^)]*\\)", "", .) %>%
             gsub("\\[[^]]*\\]", "", .) %>%
             gsub("Note=.*", "", .) %>%
             trimws(),
           Secreted = ifelse(grepl("Secreted", CleanedLocation, ignore.case = TRUE), "YES", "NO")) %>%
    left_join(Secretome %>% select(Uniprot, Evidence, Gene), by = c("UniProtID" = "Uniprot")) %>%
    mutate(Secretome = case_when(
      Evidence == "Evidence at transcript level" ~ "Evidence at transcript level",
      Evidence == "Evidence at protein level"    ~ "Evidence at protein level",
      TRUE ~ "not secreted")) %>%
    select(-Evidence)

  ### One row per target
  UniProt_Data <- Uniprot_sequences %>%
    mutate(UniProtID = rownames(.), UniProtID_short = substr(UniProtID, 1, 6)) %>%
    select(UniProtID, UniProtID_short, Mass, NetCharge) %>%
    left_join(UniProtTargets, by = c("UniProtID_short" = "UniProtID")) %>%
    left_join(UniProtTargets, by = "UniProtID", suffix = c("_short", "_full")) %>%
    mutate(Target = coalesce(Target_full, Target_short)) %>%
    select(-Target_short, -Target_full) %>%
    distinct(Target, .keep_all = TRUE) %>%
    left_join(Uniprot_subcellularlocalization %>% select(Gene, Secreted, Secretome),
              by = c("Target" = "Gene")) %>%
    filter(!is.na(Target))

  # fill missing secretion annotations via UniProt ID
  secretory_map <- UniProt_Data %>%
    select(UniProtID, Secreted, Secretome) %>%
    filter(!is.na(Secreted) | !is.na(Secretome)) %>%
    distinct(UniProtID, .keep_all = TRUE)

  UniProt_Data <- UniProt_Data %>%
    left_join(secretory_map, by = "UniProtID", suffix = c("", "_fromID")) %>%
    mutate(Secreted  = coalesce(Secreted, Secreted_fromID),
           Secretome = coalesce(Secretome, Secretome_fromID)) %>%
    select(-Secreted_fromID, -Secretome_fromID) %>%
    mutate(Secretome = replace_na(Secretome, "No Evidence"),
           Secreted  = ifelse(Target == "UBB", "NO", Secreted))   # UBB is not secreted

  Uniprot_sequences <- Uniprot_sequences %>% rownames_to_column("UniProtID")
  write.csv(UniProt_Data, file.path(data_dir, "UniProt_Data.csv"), row.names = FALSE)
  write.csv(Uniprot_sequences, file.path(data_dir, "Uniprot_sequences.csv"), row.names = FALSE)
  write.csv(Uniprot_subcellularlocalization,
            file.path(data_dir, "Uniprot_subcellularlocalization.csv"), row.names = FALSE)
}
