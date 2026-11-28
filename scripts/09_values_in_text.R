# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 09_values_in_text.R: values reported in the main text.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

## Progression rate of ALS patients in the primary cohort
PR_summary <- Clinical_Data %>%
  filter(Diagnosis == "ALS", Tears == "basal", !is.na(PR)) %>%
  summarise(n = n(), mean_PR = mean(PR), sd_PR = sd(PR), median_PR = median(PR),
            min_PR = min(PR), max_PR = max(PR))

## Detectability of targets consistently lower in TF than in all other biofluids
down_detectability_summary <- consistent_targets %>%
  filter(Color == "Downregulated") %>%
  summarise(n_total = n(),
            n_detect_le_50 = sum(OTHER <= 50, na.rm = TRUE),
            percent_detect_le_50 = 100 * n_detect_le_50 / n_total)

## Targets differing between TF and CSF only (not vs. serum or plasma)
csf_only_targets <- imap_dfr(limma_biofluids, \(res, fl) mutate(res, Comparison = paste0("TFvs", fl))) %>%
  filter(Color %in% c("Upregulated", "Downregulated")) %>%
  group_by(Target) %>%
  summarise(CSF_direction = Color[Comparison == "TFvsCSF"][1],
            csf    = any(Comparison == "TFvsCSF"),
            serum  = any(Comparison == "TFvsSERUM"),
            plasma = any(Comparison == "TFvsPLASMA"),
            .groups = "drop") %>%
  filter(csf & !serum & !plasma)

## Clinical correlations significant in >= 2 biofluids with consistent direction
repeated_significant <- imap_dfr(res_clinical, ~ mutate(.x, Biofluid = .y)) %>%
  filter(!is.na(p_value), p_value < 0.05) %>%
  group_by(Target, Clinical) %>%
  summarise(n_biofluids = n_distinct(Biofluid),
            biofluids   = paste(sort(unique(Biofluid)), collapse = ", "),
            rho_values  = paste(Biofluid, sprintf("%.2f", rho), sep = ": ", collapse = "; "),
            p_values    = paste(Biofluid, format.pval(p_value, digits = 2, eps = 0.001),
                                sep = ": ", collapse = "; "),
            direction_consistent = n_distinct(sign(rho)) == 1,
            .groups = "drop") %>%
  filter(n_biofluids >= 2, direction_consistent) %>%
  arrange(desc(n_biofluids), Target, Clinical)

## TF NfL vs. age (participants with paired TF and CSF NfL)
age_TF_result <- nfl_pairs %>%
  filter(Comparison == "TF vs CSF", is.finite(AAP), is.finite(x)) %>%
  summarise(test = list(cor.test(x, AAP, method = "pearson")), n = n()) %>%
  transmute(n,
            R        = unname(map_dbl(test, ~ .x$estimate)),
            CI_lower = map_dbl(test, ~ .x$conf.int[1]),
            CI_upper = map_dbl(test, ~ .x$conf.int[2]),
            p_value  = map_dbl(test, ~ .x$p.value))

PR_summary
down_detectability_summary
csf_only_targets
repeated_significant
age_TF_result

sessionInfo()
