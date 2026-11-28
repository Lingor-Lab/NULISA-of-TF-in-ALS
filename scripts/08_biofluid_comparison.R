# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 08_biofluid_comparison.R: Figure 3, Supplementary Figures 11-14,
# Supplementary Tables 2, 7 and 8.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

## Figure 3a: PCA of all participants in all four biofluids (raw NPQ) -----------
pca_biofluids <- run_pca(make_limma_input("NPQ", c("OTHER", "CSF", "SERUM", "PLASMA")))

fig3a <- plot_pca(pca_biofluids, "SampleMatrixType",
                  scale_color_manual(values = col_fluid[c("OTHER", "SERUM", "PLASMA", "CSF")]),
                  colour_name = "Biofluid")
ggsave("figures/Fig3a_PCA_biofluids.pdf", fig3a, width = 4, height = 4, dpi = 300, device = cairo_pdf)

## Figure 3b: Mean NPQ per target, TF vs. serum, plasma and CSF -----------------
# Mean NPQ per target and biofluid across all samples measured on the NULISA
# plates (calculated in the data preparation script; aggregated, no individual data)
mean_npq <- read_csv(file.path(data_dir, "NULISA_target_means.csv"), show_col_types = FALSE) %>%
  filter(!Target %in% excluded_targets)

plot_mean_cor <- function(x, y, xlab, ylab, colour) {
  ggplot(mean_npq, aes(x = .data[[x]], y = .data[[y]])) +
    geom_point() +
    geom_smooth(method = "lm", se = TRUE, color = colour, fill = colour) +
    labs(x = xlab, y = ylab) +
    theme_classic(base_size = 14) +
    stat_cor(method = "pearson", r.accuracy = 0.01, p.accuracy = 0.001,
             show.legend = FALSE, na.rm = TRUE) +
    scale_x_continuous(limits = c(0, 25))
}

fig3b <- plot_mean_cor("mean_NPQ_SERUM",  "mean_normNPQ_volume_Other2", "mean NPQ serum",  "mean normNPQ volume TF", col_fluid[["SERUM"]]) |
         plot_mean_cor("mean_NPQ_PLASMA", "mean_normNPQ_volume_Other2", "mean NPQ plasma", "mean normNPQ volume TF", col_fluid[["PLASMA"]]) |
         plot_mean_cor("mean_NPQ_CSF",    "mean_normNPQ_volume_Other2", "mean NPQ CSF",    "mean normNPQ volume TF", col_fluid[["CSF"]])

ggsave("figures/Fig3b_mean_NPQ_TF_vs_biofluids.pdf", fig3b, width = 9, height = 4, dpi = 300, device = cairo_pdf)

## Figure 3c-e: Volcano plots TF vs. serum, plasma and CSF ----------------------
volcano_biofluid <- function(fluid) {
  plot_volcano(limma_biofluids[[fluid]], "adj.P.Val", p_cut = p_cut_biofluids,
               fc_lines = c(-log2(5), log2(5)),
               colour_scale = scale_updown(col_fluid[["TF"]], col_fluid[[fluid]]),
               ylab = "-log10 adj. p-value", label = FALSE)
}

fig3ce <- volcano_biofluid("SERUM") | volcano_biofluid("PLASMA") | volcano_biofluid("CSF")
ggsave("figures/Fig3c-e_volcano_TF_vs_biofluids.pdf", fig3ce, width = 12, height = 4, dpi = 300, device = cairo_pdf)

## Figure 3f-g: Protein-protein interaction networks ----------------------------
# Created in STRING (Markov Cluster Algorithm, default parameters) from the
# consistently up- (f) and downregulated (g) targets exported here:
write.csv(consistent_targets, "tables/Fig3f-g_consistent_targets_for_STRING.csv", row.names = FALSE)


## Supplementary Figure 11: Mean NPQ per target between CSF and blood -----------
figS11 <- plot_mean_cor("mean_NPQ_PLASMA", "mean_NPQ_SERUM", "mean NPQ plasma", "mean NPQ serum", col_purple) |
          plot_mean_cor("mean_NPQ_PLASMA", "mean_NPQ_CSF",   "mean NPQ plasma", "mean NPQ CSF",   col_purple) |
          plot_mean_cor("mean_NPQ_SERUM",  "mean_NPQ_CSF",   "mean NPQ serum",  "mean NPQ CSF",   col_purple)
ggsave("figures/SuppFig11_mean_NPQ_CSF_vs_blood.pdf", figS11, width = 9, height = 4, dpi = 300, device = cairo_pdf)

## Supplementary Figure 12: Biofluid volcano plots by protein properties --------
# columns: serum, plasma, CSF; rows: mass, net charge, secretion
figS12 <- map(c("SERUM", "PLASMA", "CSF"), \(f)
  plot_volcano_properties(limma_biofluids[[f]], "adj.P.Val", p_cut = p_cut_biofluids,
                          fc_lines = c(-log2(5), log2(5)), ylab = "-log10 adj. p-value")) %>%
  list_flatten() %>%
  wrap_plots(ncol = 3, byrow = FALSE)
ggsave("figures/SuppFig12_volcano_biofluids_protein_properties.pdf", figS12,
       width = 15, height = 13, dpi = 300, device = cairo_pdf)

## Supplementary Figure 13: logFC of TF vs. two biofluids -----------------------
logfc_wide <- imap_dfr(limma_biofluids, \(res, fl)
  res %>% select(Target, logFC, Color) %>% mutate(comparison = paste0("TFvs", fl))) %>%
  pivot_wider(names_from = comparison, values_from = c(logFC, Color))

exclude_targets3 <- unique(consistent_targets$Target)   # significant vs. all three biofluids

plot_logfc_scatter <- function(fx, fy) {
  cx <- paste0("Color_TFvs", fx); cy <- paste0("Color_TFvs", fy)
  d <- logfc_wide %>%
    mutate(sig_x = .data[[cx]] != "Non-Significant",
           sig_y = .data[[cy]] != "Non-Significant",
           dir_x = case_when(.data[[cx]] == "Upregulated" ~ "up",
                             .data[[cx]] == "Downregulated" ~ "down"),
           dir_y = case_when(.data[[cy]] == "Upregulated" ~ "up",
                             .data[[cy]] == "Downregulated" ~ "down"),
           direction = case_when(
             sig_x & sig_y & dir_x == "up"   & dir_y == "up"   ~ "both up",
             sig_x & sig_y & dir_x == "down" & dir_y == "down" ~ "both down",
             sig_x & !sig_y & dir_x == "up"   ~ paste("up in", fx),
             sig_x & !sig_y & dir_x == "down" ~ paste("down in", fx),
             sig_y & !sig_x & dir_y == "up"   ~ paste("up in", fy),
             sig_y & !sig_x & dir_y == "down" ~ paste("down in", fy),
             TRUE ~ "other/NA"))

  cols <- c("both up" = col_purple, "both down" = col_purple, "other/NA" = "grey60")
  cols[paste(c("up in", "down in"), fx)] <- col_fluid[[fx]]
  cols[paste(c("up in", "down in"), fy)] <- col_fluid[[fy]]

  ggplot(d, aes(x = .data[[paste0("logFC_TFvs", fx)]], y = .data[[paste0("logFC_TFvs", fy)]],
                color = direction)) +
    geom_point(alpha = 0.6) +
    geom_vline(xintercept = c(-log2(5), log2(5)), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = c(-log2(5), log2(5)), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = cols, drop = FALSE) +
    labs(x = paste0("TF vs ", tolower(fx), " (logFC)"), y = paste0("TF vs ", tolower(fy), " (logFC)")) +
    geom_text_repel(data = subset(d, direction %in% c("both up", "both down") &
                                    !Target %in% exclude_targets3),
                    aes(label = Target), size = 3, max.overlaps = Inf, box.padding = 0.5,
                    point.padding = 0.3, show.legend = FALSE, min.segment.length = 0,
                    segment.size = 0.4, force = 10) +
    geom_smooth(aes(group = 1), method = "lm", se = TRUE, color = "black", linewidth = 0.6) +
    stat_cor(aes(group = 1), method = "pearson", label.x.npc = "left", label.y.npc = "top",
             size = 4, r.accuracy = 0.01, p.accuracy = 0.001) +
    theme_classic(base_size = 14) +
    theme(legend.position = "right", legend.title = element_blank())
}

# plot_logfc_scatter(x, y): x = TF vs. <x> (logFC), y = TF vs. <y> (logFC)
figS13 <- plot_logfc_scatter("SERUM", "CSF") |      # a
          plot_logfc_scatter("PLASMA", "CSF") |     # b
          plot_logfc_scatter("PLASMA", "SERUM")     # c
ggsave("figures/SuppFig13_logFC_scatter_biofluids.pdf", figS13, width = 18, height = 6, dpi = 300, device = cairo_pdf)

## Supplementary Figure 14: Significant cross-biofluid correlations, whole cohort
biofluid_values <- NULISA_Data %>%
  filter(!is.na(Diagnosis), SampleMatrixType %in% c("OTHER", "CSF", "SERUM", "PLASMA"),
         !Target %in% excluded_targets, Tears == "basal",
         !is.na(Target), is.finite(normNPQ_volume2)) %>%
  mutate(Biofluid = dplyr::recode(SampleMatrixType, OTHER = "TF")) %>%
  group_by(Patient, Target, Biofluid) %>%
  summarise(value = mean(normNPQ_volume2), .groups = "drop") %>%
  pivot_wider(names_from = Biofluid, values_from = value)

biofluid_pairs <- list(c("TF", "CSF"), c("TF", "SERUM"), c("TF", "PLASMA"),
                       c("CSF", "SERUM"), c("CSF", "PLASMA"))

cor_all_all <- map_dfr(biofluid_pairs, \(p)
  biofluid_values %>%
    transmute(Target, x = .data[[p[1]]], y = .data[[p[2]]]) %>%
    filter(is.finite(x), is.finite(y)) %>%
    group_by(Target) %>%
    filter(n() >= 3, n_distinct(x) > 1, n_distinct(y) > 1) %>%
    summarise(n = n(),
              Pearson_R = cor(x, y),
              CI_low  = cor.test(x, y, conf.level = 0.95)$conf.int[1],
              CI_high = cor.test(x, y, conf.level = 0.95)$conf.int[2],
              P_value = cor.test(x, y)$p.value,
              .groups = "drop") %>%
    mutate(Comparison = paste(p, collapse = " vs "))) %>%
  group_by(Comparison) %>%
  mutate(FDR = p.adjust(P_value, "BH"), Significant = FDR < 0.05) %>%
  ungroup() %>%
  arrange(Comparison, FDR) %>%
  mutate(Result = sprintf("R = %.2f [%.2f–%.2f]", Pearson_R, CI_low, CI_high))

figS14 <- cor_all_all %>%
  filter(grepl("TF", Comparison)) %>%
  group_by(Target) %>% filter(any(P_value < 0.05)) %>% ungroup() %>%
  mutate(Target = fct_reorder(Target, abs(Pearson_R), max)) %>%
  ggplot(aes(Target, Comparison, fill = Pearson_R)) +
  geom_tile(color = "white", linewidth = 0.3) +
  geom_text(aes(label = if_else(P_value < .05,
                                if_else(P_value <= .001, "<0.001", sprintf("%.3f", P_value)),
                                "")), size = 3) +
  scale_fill_gradient2(low = col_purple, mid = "white", high = "#00AFBB",
                       midpoint = 0, limits = c(-1, 1), name = "Pearson R") +
  labs(x = NULL, y = NULL, title = "Cross-biofluid correlations in the complete cohort") +
  coord_fixed() +
  theme_classic(base_size = 14) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
ggsave("figures/SuppFig14_cross_biofluid_correlations.pdf", figS14, width = 16, height = 5, dpi = 300, device = cairo_pdf)


## Supplementary Table 2: Detectability and direction of change per target ------
csf_direction <- limma_biofluids$CSF %>%
  transmute(Target, CSF_direction = case_when(Color == "Upregulated"   ~ "Up in TF vs CSF",
                                              Color == "Downregulated" ~ "Down in TF vs CSF",
                                              TRUE ~ NA_character_))

blood_direction <- bind_rows(limma_biofluids$SERUM  %>% mutate(Fluid = "Serum"),
                             limma_biofluids$PLASMA %>% mutate(Fluid = "Plasma")) %>%
  filter(Color %in% c("Upregulated", "Downregulated")) %>%
  group_by(Target, Color) %>%
  summarise(n = n_distinct(Fluid), .groups = "drop") %>%
  filter(n == 2) %>%
  transmute(Target, Blood_direction = if_else(Color == "Upregulated",
                                              "Up in TF vs blood", "Down in TF vs blood"))

target_summary <- limma_biofluids$CSF %>%
  distinct(Target) %>%
  left_join(target_detectability_wide %>% select(Target, OTHER), by = "Target") %>%
  left_join(csf_direction, by = "Target") %>%
  left_join(blood_direction, by = "Target") %>%
  rowwise() %>%
  mutate(Direction = paste(na.omit(c(CSF_direction, Blood_direction)), collapse = "; "),
         Direction = if_else(Direction == "", "No significant difference", Direction)) %>%
  ungroup() %>%
  select(Target, TF_detectability = OTHER, Direction)

tableS2 <- target_detectability_wide %>%
  select(Target, ProteinName, TF = OTHER, CSF, PLASMA, SERUM) %>%
  left_join(target_summary %>% select(Target, Direction), by = "Target") %>%
  arrange(Target)

write.csv(tableS2, "tables/SuppTable2_detectability_and_direction.csv", row.names = FALSE)


## Supplementary Table 7: limma, TF vs. serum, plasma and CSF -------------------
write.csv(imap_dfr(limma_biofluids, \(res, fl)
            res %>% select(Target, logFC, AveExpr, t, P.Value, adj.P.Val, B) %>%
              mutate(Comparison = paste0("TF vs ", fl))),
          "tables/SuppTable7_limma_TF_vs_biofluids.csv", row.names = FALSE)

## Supplementary Table 8: Cross-biofluid correlations (Supplementary Figure 14) --
write.csv(cor_all_all %>%
            filter(grepl("TF", Comparison), P_value < 0.05) %>%
            select(Target, Comparison, n, Pearson_R, CI_low, CI_high, P_value, FDR),
          "tables/SuppTable8_significant_TF_correlations.csv", row.names = FALSE)
