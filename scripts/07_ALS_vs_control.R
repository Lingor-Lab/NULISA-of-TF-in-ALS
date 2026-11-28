# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 07_ALS_vs_control.R: Figure 2, Supplementary Figures 7-10,
# Supplementary Tables 5 and 6.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

## Figure 2a: Volcano plot ALS vs. control in TF --------------------------------
volcano_ALS <- function(res, up_colour) {
  plot_volcano(res, "P.Value", p_cut = 0.1, fc_lines = c(log2(1), -log2(1)),
               colour_scale = scale_updown(up_colour, col_purple), ylab = "-log10 p-value")
}

fig2a <- volcano_ALS(limma_ALS$TF, col_orange)
ggsave("figures/Fig2a_volcano_ALS_vs_CTRL_TF.pdf", fig2a, width = 4.5, height = 6, dpi = 300, device = cairo_pdf)

## Figure 2b: Correlation of significant targets between TF and other biofluids -
# Pearson correlation per target between TF and another biofluid (n = 50).
# The published Figure 2b / Supplementary Table 6 were produced with
# volume-normalised TF values (normNPQ_volume2).
cor_one_min <- function(d, target, x = "OTHER", y = "SERUM", method = "pearson",
                        value = "normNPQ_volume2") {
  wide <- d %>%
    filter(Target == target, Tears == "basal", !is.na(Diagnosis),
           SampleMatrixType %in% c(x, y)) %>%
    group_by(Patient, SampleMatrixType) %>%
    summarise(val = mean(.data[[value]], na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = SampleMatrixType, values_from = val) %>%
    filter(!is.na(.data[[x]]), !is.na(.data[[y]]))

  if (nrow(wide) < 3) {
    return(tibble(Target = target, r = NA_real_, ci_lower = NA_real_, ci_upper = NA_real_,
                  p_value = NA_real_, pair = paste0(x, "_vs_", y)))
  }
  ct <- suppressWarnings(cor.test(wide[[x]], wide[[y]], method = method))
  tibble(Target = target, r = unname(ct$estimate),
         ci_lower = ct$conf.int[1], ci_upper = ct$conf.int[2],
         p_value = ct$p.value, pair = paste0(x, "_vs_", y))
}

cor_TF_biofluids <- map_dfr(c("SERUM", "PLASMA", "CSF"), \(f)
  map_dfr(sig_targets, ~ cor_one_min(NULISA_Data, .x, x = "OTHER", y = f))) %>%
  arrange(pair, p_value)

heat_TF_biofluids <- cor_TF_biofluids %>%
  mutate(Fluid  = toupper(sub(".*_vs_", "", pair)),
         Target = factor(Target),
         Fluid  = factor(Fluid, levels = c("CSF", "PLASMA", "SERUM")),
         sig    = sig_symbol(p_value))

fig2b <- plot_cor_tiles(heat_TF_biofluids, y = "Fluid", fill = "r", fill_name = "Pearson r")
ggsave("figures/Fig2b_correlation_TF_vs_biofluids.pdf", fig2b, width = 10, height = 6, dpi = 300, device = cairo_pdf)

## Figure 2c: Spearman correlation of significant targets with clinical data ----
clin_vars <- c("AAP", "AAO", "DD", "ALSFRSR_1", "VC_percent", "PR")

cor_all_clinical_spearman <- function(d, clinical, targets, fluid = "OTHER") {
  results <- map_dfr(targets, function(target_name) {
    wide <- d %>%
      filter(Target == target_name, Tears == "basal", Diagnosis == "ALS",
             !is.na(Patient), SampleMatrixType == fluid) %>%
      group_by(Patient) %>%
      summarise(val = mean(normNPQ_median, na.rm = TRUE), .groups = "drop") %>%
      mutate(val = replace(val, is.nan(val), NA_real_)) %>%
      left_join(select(clinical, Patient, all_of(clin_vars)), by = "Patient")

    map_dfr(clin_vars, function(cv) {
      ok <- complete.cases(wide$val, wide[[cv]])
      x <- wide$val[ok]; y <- wide[[cv]][ok]; n <- length(x)
      if (n < 3 || n_distinct(x) < 2 || n_distinct(y) < 2) {
        return(tibble(Target = target_name, Clinical = cv, n = n, rho = NA_real_,
                      p_value = NA_real_, pair = paste0(fluid, "_vs_", cv)))
      }
      ct <- suppressWarnings(cor.test(x, y, method = "spearman", exact = FALSE))
      tibble(Target = target_name, Clinical = cv, n = n, rho = unname(ct$estimate),
             p_value = ct$p.value, pair = paste0(fluid, "_vs_", cv))
    })
  })
  results %>% mutate(p_adj_FDR = p.adjust(p_value, method = "BH"))
}

# progression rate: only patients with two ALSFRS-R measurements (PR_2visits, n = 24)
res_clinical <- map(c(TF = "OTHER", CSF = "CSF", SERUM = "SERUM", PLASMA = "PLASMA"),
                    \(f) cor_all_clinical_spearman(NULISA_Data, Clinical_Data %>% mutate(PR = PR_2visits),
                                                  sig_targets, fluid = f))

heat_clinical <- res_clinical$TF %>%
  mutate(Clinical = factor(Clinical, levels = clin_vars),
         sig = sig_symbol(p_value, trend = TRUE))

fig2c <- plot_cor_tiles(heat_clinical, y = "Clinical", fill = "rho", fill_name = "Spearman rho")
ggsave("figures/Fig2c_correlation_TF_vs_clinical.pdf", fig2c, width = 10, height = 6, dpi = 300, device = cairo_pdf)

## Figure 2d: ALS vs. control differences of TF targets across biofluids --------
# turquoise = higher in ALS, purple = higher in controls
dot_data <- imap_dfr(limma_ALS, \(res, fl) mutate(res, Biofluid = fl)) %>%
  filter(Target %in% sig_targets) %>%
  mutate(Significant = Color %in% c("Upregulated", "Downregulated"),
         signed_logp = sign(logFC) * -log10(P.Value),
         abs_logFC   = abs(logFC),
         Biofluid    = factor(Biofluid, levels = c("TF", "CSF", "SERUM", "PLASMA")),
         Target      = factor(Target, levels = sort(sig_targets)))

limit <- quantile(abs(dot_data$signed_logp), 0.95, na.rm = TRUE)

fig2d <- ggplot(dot_data, aes(x = Target, y = Biofluid)) +
  geom_point(aes(size = abs_logFC, fill = signed_logp),
             shape = 21, color = "white", stroke = 0.4) +
  geom_point(data = dot_data %>% filter(Significant), aes(size = abs_logFC),
             shape = 21, fill = NA, color = "black", stroke = 0.6) +
  scale_fill_gradient2(low = col_purple, mid = "white", high = "#00AFBB", midpoint = 0,
                       limits = c(-limit, limit), oob = scales::squish,
                       name = expression(sign(logFC) %*% -log[10](P))) +
  scale_size_continuous(name = "|logFC|", range = c(2.5, 7), transform = "sqrt") +
  labs(x = NULL, y = NULL) +
  theme_bw(base_size = 14) +
  theme(panel.grid = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "bottom", legend.box = "horizontal")

ggsave("figures/Fig2d_dotplot_ALS_vs_CTRL_biofluids.pdf", fig2d, width = 10, height = 3, dpi = 300, device = cairo_pdf)

## Figure 2e: NULISA NfL (NEFL) vs. CSF NfL measured by SIMOA (ALS) -------------
nfl_simoa <- NULISA_Data %>%
  filter(Target == "NEFL", Diagnosis == "ALS", !is.na(Patient),
         SampleMatrixType %in% c("OTHER", "CSF", "SERUM", "PLASMA"), Tears == "basal") %>%
  group_by(Patient, SampleMatrixType) %>%
  summarise(value = mean(normNPQ_median, na.rm = TRUE),
            LOD_status = case_when(any(LOD_status == "fail", na.rm = TRUE) ~ "fail",
                                   any(LOD_status == "pass", na.rm = TRUE) ~ "pass",
                                   TRUE ~ NA_character_),
            .groups = "drop") %>%
  left_join(Clinical_Data %>% select(Patient, NfL), by = "Patient") %>%
  filter(!is.na(NfL)) %>%
  mutate(Biofluid   = factor(dplyr::recode(SampleMatrixType, OTHER = "TF"),
                             levels = c("TF", "CSF", "PLASMA", "SERUM")),
         LOD_status = factor(LOD_status, levels = c("pass", "fail")))

fig2e <- ggplot(nfl_simoa, aes(NfL, value)) +
  geom_point(aes(shape = LOD_status), color = "black", size = 2.5) +
  geom_smooth(aes(color = Biofluid, fill = Biofluid), method = "lm", se = TRUE) +
  stat_cor(method = "pearson", color = "black", na.rm = TRUE, r.accuracy = 0.01,
           p.accuracy = 0.001, label.x.npc = "left", label.y.npc = "top") +
  facet_wrap(~ Biofluid, nrow = 1, scales = "free_y") +
  scale_shape_manual(values = c(pass = 16, fail = 1),
                     labels = c(pass = "≥ LOD", fail = "< LOD"), name = NULL) +
  scale_color_manual(values = col_fluid, guide = "none") +
  scale_fill_manual(values = col_fluid, guide = "none") +
  labs(y = "NEFL [NPQ]", x = "NfL CSF [pg/ml]") +
  theme_classic() +
  theme(legend.position = "bottom", strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

ggsave("figures/Fig2e_NfL_NULISA_vs_SIMOA.pdf", fig2e, width = 10, height = 4, dpi = 300, device = cairo_pdf)


## Supplementary Figure 7: PCA of TF of ALS patients (n = 32) -------------------
pca_tf_als <- run_pca(make_limma_input("normNPQ_median", "OTHER", diagnosis = "ALS"))

figS7 <- plot_pca(pca_tf_als, "AAP", scale_color_gradient(high = col_purple, low = "#E7B800"),
                  colour_name = "age", open_na = TRUE) +
         plot_pca(pca_tf_als, "Sex", scale_color_manual(values = c(Female = "#C906AE", Male = "#00AFBB")),
                  open_na = TRUE) +
         plot_pca(pca_tf_als, "Site", scale_color_manual(values = c(bulbar = "#00AFBB", spinal = col_orange,
                                                                    axial = "#E7B800")),
                  colour_name = "onset", open_na = TRUE) +
         plot_pca(pca_tf_als, "ALSFRSR_1", scale_color_gradient(low = "#CFC4FD", high = col_purple),
                  colour_name = "ALSFRS-R", open_na = TRUE) +
         plot_pca(pca_tf_als, "PR", scale_color_gradient(low = "#C2FBFF", high = "#00858F"),
                  open_na = TRUE) +
         plot_pca(pca_tf_als, "NfL", scale_color_gradient(low = "#FED3C2", high = "#B63502"),
                  open_na = TRUE) +
         plot_layout(ncol = 3)
ggsave("figures/SuppFig7_PCA_TF_ALS_clinical.pdf", figS7, width = 13.5, height = 9, dpi = 300, device = cairo_pdf)

## Supplementary Figure 8: Volcano plots ALS vs. control in CSF, serum, plasma --
figS8 <- cowplot::plot_grid(
  volcano_ALS(limma_ALS$CSF,   col_fluid[["CSF"]]),
  volcano_ALS(limma_ALS$SERUM, col_fluid[["SERUM"]]),
  volcano_ALS(limma_ALS$PLASMA, col_fluid[["PLASMA"]]) +
    scale_y_continuous(limits = c(0, 6), breaks = 0:6, expand = expansion(mult = 0)) +
    ggbreak::scale_y_cut(breaks = 4, which = c(1, 2), scales = c(1, 8), space = 0.1),
  nrow = 1, align = "h")
ggsave("figures/SuppFig8_volcano_ALS_vs_CTRL_CSF_serum_plasma.pdf", figS8,
       width = 12, height = 6, units = "in", limitsize = FALSE, device = cairo_pdf)

## Supplementary Figure 9: Volcano plot ALS vs. control in TF, n = 58 -----------
figS9 <- volcano_ALS(limma_ALS_TF_all, col_orange)
ggsave("figures/SuppFig9_volcano_ALS_vs_CTRL_TF_all.pdf", figS9, width = 4.5, height = 6, dpi = 300, device = cairo_pdf)

## Supplementary Figure 10: NULISA NfL across biofluids (n = 50) ----------------
fluids <- c("OTHER", "CSF", "SERUM", "PLASMA")
fluid_labels <- c(OTHER = "TF", CSF = "CSF", SERUM = "SERUM", PLASMA = "PLASMA")
col_pairs <- c("TF vs CSF" = "#E7B800", "TF vs SERUM" = col_orange, "TF vs PLASMA" = "#C906AE",
               "CSF vs SERUM" = col_purple, "CSF vs PLASMA" = col_purple, "SERUM vs PLASMA" = col_purple)

nfl_wide <- NULISA_Data %>%
  filter(Target == "NEFL", Diagnosis %in% c("ALS", "CTRL"), !is.na(Patient),
         SampleMatrixType %in% fluids, Tears == "basal") %>%
  group_by(Patient, SampleMatrixType) %>%
  summarise(value = mean(normNPQ_median, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = SampleMatrixType, values_from = value) %>%
  left_join(NULISA_Data %>%
              filter(Target == "NEFL", SampleMatrixType == "OTHER", Tears == "basal") %>%
              distinct(Patient, LOD_status),
            by = "Patient") %>%
  left_join(Clinical_Data %>% select(Patient, AAP, PR), by = "Patient")

nfl_pairs <- map_dfr(combn(fluids, 2, simplify = FALSE), \(p)
  nfl_wide %>%
    transmute(Patient, LOD_status, PR, AAP, x = .data[[p[1]]], y = .data[[p[2]]],
              Comparison = paste(fluid_labels[p[1]], "vs", fluid_labels[p[2]])) %>%
    filter(is.finite(x), is.finite(y))) %>%
  mutate(LOD_status = if_else(grepl("TF", Comparison),
                              coalesce(as.character(LOD_status), "pass"), "pass"))

cor_nfl_pairs <- nfl_pairs %>%
  group_by(Comparison) %>%
  group_modify(~ {
    ct <- cor.test(.x$x, .x$y, method = "pearson")
    tibble(n = nrow(.x), R = unname(ct$estimate), CI_lower = ct$conf.int[1],
           CI_upper = ct$conf.int[2], p_value = ct$p.value)
  }) %>%
  ungroup()

figS10 <- ggplot(nfl_pairs, aes(x, y)) +
  geom_point(aes(shape = LOD_status), size = 3) +
  scale_shape_manual(values = c(pass = 16, fail = 1), na.value = 16) +
  geom_smooth(aes(color = Comparison, fill = Comparison), method = "lm", se = TRUE) +
  stat_cor(method = "pearson", color = "black", r.accuracy = 0.01, p.accuracy = 0.001, na.rm = TRUE) +
  facet_wrap(~ Comparison, scales = "free", nrow = 1) +
  scale_color_manual(values = col_pairs) +
  scale_fill_manual(values = col_pairs) +
  labs(x = "NfL (median-normalized NPQ): first biofluid",
       y = "NfL (median-normalized NPQ): second biofluid") +
  theme_classic(base_size = 14) +
  theme(legend.position = "none")
ggsave("figures/SuppFig10_NfL_correlation_biofluids.pdf", figS10, width = 16, height = 6, dpi = 300, device = cairo_pdf)


## Supplementary Table 5: limma, ALS vs. control in all biofluids ---------------
write.csv(imap_dfr(limma_ALS, \(res, fl) mutate(res, Biofluid = fl)),
          "tables/SuppTable5_limma_ALS_vs_CTRL_all_biofluids.csv", row.names = FALSE)

## Supplementary Table 6: Significant TF-biofluid correlations of Figure 2b -----
write.csv(cor_TF_biofluids %>% filter(p_value < 0.05),
          "tables/SuppTable6_correlations_sig_targets_TF_vs_biofluids.csv", row.names = FALSE)
