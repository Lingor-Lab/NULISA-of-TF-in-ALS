# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 05_detectability_normalisation.R: Figure 1b-c, Supplementary Figures 1-3.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

# Figure 1a: schematic, created with BioRender (no code).

## Figure 1b: Detectability of 124 targets in TF (raw NPQ) ----------------------
plot_detectability <- function(fluid, title) {
  NULISA_Data %>%
    filter(SampleMatrixType == fluid, !Target %in% excluded_targets, !is.na(Diagnosis)) %>%
    ggplot(aes(x = reorder(Target, -Detectability), y = Detectability)) +
    geom_boxplot(size = 0.25, outlier.size = 0.4, aes(fill = Detectability_percentage)) +
    scale_fill_gradient(low = "#C906AE", high = "#E7B800") +
    geom_hline(yintercept = 0, color = "darkgrey", linetype = "solid", linewidth = 0.5) +
    annotate("text", x = 1, y = 1, label = "LoD", color = "darkgrey", size = 3, hjust = 0) +
    labs(title = title, y = "NPQ - LOD", fill = "detectability [%]") +
    theme_classic() +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
          axis.title.x = element_blank(),
          legend.position = "top", legend.direction = "horizontal",
          legend.title.position = "top")
}

fig1b <- plot_detectability("OTHER", "Detectability TF")
ggsave("figures/Fig1b_detectability_TF.pdf", fig1b, width = 15, height = 6, dpi = 300, device = cairo_pdf)

## Figure 1c: PCA of TF (n = 58) with different normalisation strategies --------
normalisations <- c(raw    = "NPQ",
                    WL     = "normNPQ2",
                    volume = "normNPQ_volume2",
                    median = "normNPQ_median")

inputs_norm <- map(normalisations, \(v) make_limma_input(v, "OTHER", basal_only = FALSE))
pca_norm    <- map(inputs_norm, run_pca)

fig1c <- imap(pca_norm, \(p, nm)
  plot_pca(p, "RL_total", scale_color_gradient(high = "#E7B800", low = col_purple),
           colour_name = "WL", title = nm)) %>%
  wrap_plots(nrow = 1)

ggsave("figures/Fig1c_PCA_TF_normalisation.pdf", fig1c, width = 16, height = 4, dpi = 300, device = cairo_pdf)


## Supplementary Figure 1: Detectability in CSF, plasma and serum ----------------
figS1 <- plot_detectability("CSF", "Detectability CSF") /
         plot_detectability("PLASMA", "Detectability plasma") /
         plot_detectability("SERUM", "Detectability serum")
ggsave("figures/SuppFig1_detectability_CSF_plasma_serum.pdf", figS1, width = 15, height = 18, dpi = 300, device = cairo_pdf)

## Supplementary Figure 2: Heatmaps of TF expression by normalisation strategy --

heatmaps_norm <- map(names(inputs_norm), \(nm) {
  ann <- inputs_norm[[nm]]$metadata %>%
    select(SampleID, Diagnosis, RL_total) %>%
    column_to_rownames("SampleID")
  pheatmap(mat = as.matrix(inputs_norm[[nm]]$expression),
           scale = "row",
           clustering_distance_rows = "euclidean",
           clustering_distance_cols = "euclidean",
           show_colnames = FALSE,
           color = colorRampPalette(c(col_purple, "white", col_orange))(100),
           breaks = seq(-3, 3, length.out = 101),
           annotation_col = ann,
           annotation_colors = annotation_colors["Diagnosis"],
           silent = TRUE)$gtable
})

# a) raw, b) WL, c) volume, d) median
figS2 <- cowplot::plot_grid(plotlist = heatmaps_norm, ncol = 2, labels = c("a", "b", "c", "d"))
ggsave("figures/SuppFig2_heatmaps_TF_normalisation.pdf", figS2, width = 14, height = 20, device = cairo_pdf)

## Supplementary Figure 3: PCA of TF (n = 58) by clinical parameters ------------
pca_tf_all <- pca_norm$median

figS3 <- plot_pca(pca_tf_all, "AAP", scale_color_gradient(high = col_purple, low = "#E7B800"),
                  colour_name = "age", shape = "Tears") +
         plot_pca(pca_tf_all, "Sex", scale_color_manual(values = c(Female = "#C906AE", Male = "#00AFBB")),
                  shape = "Tears") +
         plot_pca(pca_tf_all, "Diagnosis", scale_color_manual(values = c(CTRL = col_purple, ALS = col_orange)),
                  shape = "Tears") +
         plot_pca(pca_tf_all, "RL_total", scale_color_gradient(high = "#E7B800", low = col_purple),
                  colour_name = "WL", shape = "Tears") +
         plot_layout(ncol = 2)
ggsave("figures/SuppFig3_PCA_TF_clinical.pdf", figS3, width = 9, height = 9, dpi = 300, device = cairo_pdf)
