# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 06_tear_volume.R: low vs. high TF volume - Supplementary Figures 4-6,
# Supplementary Table 4.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

## Supplementary Figure 4: Distribution of single-eye wetting lengths -----------
figS4 <- Clinical_Data %>%
  select(RL_left, RL_right) %>%
  pivot_longer(cols = everything(), names_to = "Side", values_to = "RL") %>%
  filter(!is.na(RL)) %>%
  ggplot(aes(x = RL)) +
  geom_histogram(binwidth = 1, color = "black", fill = "#00AFBB") +
  labs(x = "Wetting length", y = "Number of measurements") +
  theme_classic()
ggsave("figures/SuppFig4_histogram_wetting_length.pdf", figS4, width = 6, height = 4, dpi = 300, device = cairo_pdf)

## Supplementary Figure 5: Volcano plots high vs. low TF volume -----------------
tears_props <- plot_volcano_properties(limma_tears, "adj.P.Val", p_cut = 0.05, fc_lines = 0,
                                       ylab = "-log10 adj. p-value")
figS5 <- plot_volcano(limma_tears, "adj.P.Val", p_cut = 0.05, fc_lines = 0,
                      colour_scale = scale_updown(col_purple, "#00AFBB"),
                      ylab = "-log10 adj. p-value") +
         tears_props$mass + tears_props$secretion + tears_props$netcharge +
         plot_layout(ncol = 2)
ggsave("figures/SuppFig5_volcano_basal_vs_reflex.pdf", figS5, width = 9, height = 10, dpi = 300, device = cairo_pdf)

## Supplementary Figure 6: Heatmap of targets differing between low/high volume -
tf_expression_t <- as.data.frame(t(input_tf_all$expression))

ann_col <- input_tf_all$metadata %>%
  select(SampleID, Diagnosis, RL_total, Tears) %>%
  filter(SampleID %in% rownames(tf_expression_t)) %>%
  mutate(RL_total = as.numeric(as.character(RL_total))) %>%
  arrange(is.na(RL_total), -RL_total) %>%
  column_to_rownames("SampleID")

targets_plot <- limma_tears %>%
  filter(Color %in% c("Upregulated", "Downregulated")) %>%
  pull(Target) %>%
  intersect(colnames(tf_expression_t))

mat_sorted <- t(as.matrix(tf_expression_t[rownames(ann_col), targets_plot, drop = FALSE]))

cairo_pdf("figures/SuppFig6_heatmap_basal_vs_reflex.pdf", width = 12, height = 6)
pheatmap(mat = mat_sorted,
         scale = "row",
         cluster_cols = FALSE,   # columns sorted by wetting length
         clustering_distance_rows = "euclidean",
         show_colnames = FALSE,
         show_rownames = TRUE,
         color = colorRampPalette(c(col_purple, "white", col_orange))(100),
         breaks = seq(-3, 3, length.out = 101),
         annotation_col = ann_col,
         annotation_colors = annotation_colors)
dev.off()


## Supplementary Table 4: limma, basal vs. reflex TF ----------------------------
write.csv(limma_tears %>% select(Target, logFC, AveExpr, t, P.Value, adj.P.Val, B),
          "tables/SuppTable4_limma_basal_vs_reflex.csv", row.names = FALSE)
