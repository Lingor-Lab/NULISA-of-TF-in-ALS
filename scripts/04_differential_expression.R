# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 04_differential_expression.R: limma analyses (ALS vs. control per biofluid,
# low vs. high TF volume, TF vs. CSF/serum/plasma).
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

# TF of all 58 participants, median-normalised (basal vs. reflex, PCA, heatmaps)
input_tf_all <- make_limma_input("normNPQ_median", "OTHER", basal_only = FALSE)

## ALS vs. control, per biofluid (basal cohort, n = 50; median-normalised TF)
# TF: adjusted for age, sex and wetting length; CSF, serum, plasma: age and sex
covariates_ALS <- list(TF     = c("AAP", "Sex", "RL_total"),
                       CSF    = c("AAP", "Sex"),
                       SERUM  = c("AAP", "Sex"),
                       PLASMA = c("AAP", "Sex"))
limma_ALS <- imap(c(TF = "OTHER", CSF = "CSF", SERUM = "SERUM", PLASMA = "PLASMA"),
                  \(f, nm) fit_limma_diagnosis(make_limma_input("normNPQ_median", fluids = f),
                                               covariates = covariates_ALS[[nm]]))

## ALS vs. control in TF including high-volume samples (n = 58; sensitivity analysis)
limma_ALS_TF_all <- fit_limma_diagnosis(input_tf_all, covariates = covariates_ALS$TF)

## Basal vs. reflex TF (n = 50 vs. 8)
limma_tears <- fit_limma_tears(input_tf_all) %>% add_protein_properties()

## TF vs. CSF, serum and plasma (whole basal cohort, n = 50; volume-normalised TF)
input_biofluids <- make_limma_input("normNPQ_volume2", c("OTHER", "CSF", "SERUM", "PLASMA"))
limma_biofluids <- fit_limma_biofluids(input_biofluids) %>% map(add_protein_properties)

## Targets differentially expressed in TF between ALS and controls (Figure 2b-d)
sig_targets <- limma_ALS$TF %>%
  filter(!grepl("^\\s*non[- ]?signific", Color, ignore.case = TRUE)) %>%
  pull(Target) %>%
  unique()

## Targets consistently up-/downregulated in TF vs. all three biofluids (Figure 3f-g)
consistent_targets <- imap_dfr(limma_biofluids, \(res, fl) mutate(res, Comparison = paste0("TFvs", fl))) %>%
  filter(Color %in% c("Upregulated", "Downregulated")) %>%
  group_by(Target, Color) %>%
  summarise(n = n(), .groups = "drop") %>%
  filter(n == 3) %>%
  left_join(target_detectability_wide %>% select(Target, OTHER), by = "Target")
