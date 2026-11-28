# =============================================================================
# Tear Fluid Biomarkers for ALS: A Cross-Biofluid NULISA Study
# Demleitner et al. (2026)
#
# 02_functions.R: helper functions for limma, PCA, heatmaps and plots.
# Run the scripts in numerical order from the repository root (see README).
# =============================================================================

## 3.1 Expression matrix + sample metadata for limma, PCA and heatmaps ---------
# value      : NPQ column to use (e.g. "normNPQ_median", "normNPQ_volume2")
# fluids     : SampleMatrixType(s) to include
# basal_only : TRUE = exclude the 8 high-volume (reflex) TF participants
# diagnosis  : optional restriction, e.g. "ALS"
make_limma_input <- function(value, fluids = "OTHER", basal_only = TRUE, diagnosis = NULL) {
  d <- NULISA_Data %>% filter(SampleMatrixType %in% fluids, !is.na(Diagnosis))
  if (basal_only)         d <- d %>% filter(Tears == "basal")
  if (!is.null(diagnosis)) d <- d %>% filter(Diagnosis %in% diagnosis)
  d <- d %>% mutate(SampleID = paste(Patient, SampleMatrixType, sep = "_"))

  expression <- d %>%
    select(Target, SampleID, value = all_of(value)) %>%
    pivot_wider(names_from = SampleID, values_from = value) %>%
    filter(!Target %in% excluded_targets) %>%
    column_to_rownames("Target")

  metadata <- d %>%
    distinct(SampleID, .keep_all = TRUE) %>%
    select(SampleID, Patient, SampleMatrixType, Diagnosis, Tears) %>%
    mutate(Diagnosis = as.character(Diagnosis)) %>%
    left_join(Clinical_Data %>% select(Patient, RL_total, Site, ALSFRSR_1, AAP, Sex, PR, NfL),
              by = "Patient")

  # columns of the expression matrix in the same order as the metadata rows
  expression <- expression[, metadata$SampleID, drop = FALSE]
  stopifnot(identical(colnames(expression), metadata$SampleID))

  list(expression = expression, metadata = metadata)
}

## 3.2 limma models ------------------------------------------------------------

# ALS vs. control, adjusted for covariates (default: age and sex);
# significance: unadjusted p < 0.1
fit_limma_diagnosis <- function(input, covariates = c("AAP", "Sex")) {
  md <- input$metadata %>% mutate(Diagnosis = factor(Diagnosis, levels = c("CTRL", "ALS")))
  design <- model.matrix(reformulate(c("Diagnosis", covariates)), data = md)
  rownames(design) <- md$Patient
  fit <- eBayes(lmFit(input$expression, design))
  topTable(fit, coef = "DiagnosisALS", number = Inf) %>%
    rownames_to_column("Target") %>%
    mutate(Color = ifelse(P.Value < 0.1 & logFC > 0, "Upregulated",
                          ifelse(P.Value < 0.1 & logFC < 0, "Downregulated", "Non-Significant")))
}

# basal (low-volume) vs. reflex (high-volume) TF, adjusted for age and sex;
# significance: BH-adjusted p < 0.05, no fold-change threshold
fit_limma_tears <- function(input) {
  md <- input$metadata %>%
    mutate(Tears = relevel(factor(Tears, levels = c("basal", "reflex")), ref = "reflex"))
  design <- model.matrix(~ Tears + AAP + Sex, data = md)
  rownames(design) <- md$Patient
  fit <- eBayes(lmFit(input$expression, design))
  topTable(fit, coef = "Tearsbasal", number = Inf) %>%
    rownames_to_column("Target") %>%
    mutate(Color = ifelse(adj.P.Val < 0.05 & logFC > 0, "Upregulated",
                          ifelse(adj.P.Val < 0.05 & logFC < 0, "Downregulated", "Non-Significant")))
}

# TF vs. CSF / serum / plasma (contrasts, no covariates);
# significance: |FC| > 5 and BH-adjusted p < p_cut_biofluids
p_cut_biofluids <- 0.01
fit_limma_biofluids <- function(input) {
  design <- model.matrix(~ 0 + SampleMatrixType, data = input$metadata)
  colnames(design) <- c("CSF", "OTHER", "PLASMA", "SERUM")
  rownames(design) <- input$metadata$Patient
  fit <- lmFit(input$expression, design)
  contrasts <- makeContrasts(OTHER_vs_CSF    = OTHER - CSF,
                             OTHER_vs_SERUM  = OTHER - SERUM,
                             OTHER_vs_PLASMA = OTHER - PLASMA,
                             levels = design)
  fit_contrasts <- eBayes(contrasts.fit(fit, contrasts))
  map(c(SERUM = "OTHER_vs_SERUM", PLASMA = "OTHER_vs_PLASMA", CSF = "OTHER_vs_CSF"), \(cf)
    topTable(fit_contrasts, coef = cf, number = Inf) %>%
      rownames_to_column("Target") %>%
      mutate(Color = ifelse(
        abs(logFC) > log2(5) & adj.P.Val < p_cut_biofluids,
        ifelse(logFC > log2(5), "Upregulated",
               ifelse(logFC < -log2(5), "Downregulated", "Non-Significant")),
        "Non-Significant")))
}

# add mass, net charge and secretion status to a limma result
add_protein_properties <- function(res) {
  res %>%
    left_join(UniProt_Data %>% select(Target, Mass, NetCharge, Secreted, Secretome), by = "Target") %>%
    mutate(Secreted2 = case_when(Secreted == "YES" ~ "YES",
                                 is.na(Secreted) | Secreted == "NO" ~ "NO"))
}

## 3.3 Plots -------------------------------------------------------------------

scale_updown <- function(up, down) {
  scale_color_manual(values = c("Upregulated" = up, "Downregulated" = down,
                                "Non-Significant" = "black"))
}

# volcano plot; label = TRUE labels significant targets (column Color).
# logFC > 0 (right): higher in ALS / basal TF / TF, respectively
plot_volcano <- function(res, p_col, p_cut, fc_lines, colour_scale, ylab,
                         colour_by = "Color", show_legend = FALSE, label = TRUE) {
  g <- ggplot(res, aes(x = logFC, y = -log10(.data[[p_col]]), color = .data[[colour_by]])) +
    geom_point(alpha = 0.8) +
    geom_vline(xintercept = fc_lines, linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(p_cut), linetype = "dashed", color = "grey40") +
    colour_scale +
    labs(x = "log2FC", y = ylab) +
    theme_classic(base_size = 14) +
    theme(legend.position = if (show_legend) "right" else "none")
  if (label) {
    g <- g + geom_text_repel(data = res %>% filter(Color != "Non-Significant"),
                             aes(label = gsub("β", "beta", Target)),
                             max.overlaps = 50, size = 3, box.padding = 0.3)
  }
  g
}

# volcano plots coloured by mass, net charge and secretion status
plot_volcano_properties <- function(res, p_col, p_cut, fc_lines, ylab) {
  max_abs <- max(res$NetCharge, na.rm = TRUE)
  list(
    mass = plot_volcano(res, p_col, p_cut, fc_lines, ylab = ylab, colour_by = "Mass",
                        show_legend = TRUE, label = FALSE,
                        colour_scale = scale_color_gradient(low = col_purple, high = col_orange)),
    netcharge = plot_volcano(res, p_col, p_cut, fc_lines, ylab = ylab, colour_by = "NetCharge",
                             show_legend = TRUE, label = FALSE,
                             colour_scale = scale_color_gradient2(
                               midpoint = 0, low = col_purple, mid = "white", high = col_orange,
                               limits = c(-max_abs, max_abs), oob = scales::squish)),
    secretion = plot_volcano(res, p_col, p_cut, fc_lines, ylab = ylab, colour_by = "Secretome",
                             show_legend = TRUE, label = FALSE,
                             colour_scale = scale_color_manual(values = c(
                               "Evidence at protein level"    = "#00AFBB",
                               "Evidence at transcript level" = "#00AFBB",
                               "not secreted"                 = col_orange,
                               "No Evidence"                  = col_orange)))
  )
}

# PCA (variables centred and scaled to unit variance)
run_pca <- function(input) {
  pca <- prcomp(t(input$expression), center = TRUE, scale. = TRUE)
  list(pca      = pca,
       variance = 100 * pca$sdev^2 / sum(pca$sdev^2),
       scores   = as.data.frame(pca$x[, 1:4]) %>%
         mutate(SampleID = rownames(pca$x)) %>%
         left_join(input$metadata, by = "SampleID"))
}

# PC1 vs. PC2; open_na = TRUE draws participants with missing values as empty dots
plot_pca <- function(p, colour, colour_scale, colour_name = colour, shape = NULL,
                     title = NULL, open_na = FALSE) {
  d <- p$scores
  mapping <- if (is.null(shape)) aes(color = .data[[colour]]) else
    aes(color = .data[[colour]], shape = .data[[shape]])
  g <- ggplot(d, aes(x = PC1, y = PC2))
  if (open_na) {
    g <- g + geom_point(data = d[is.na(d[[colour]]), ], shape = 1, size = 3, color = "black")
    d <- d[!is.na(d[[colour]]), ]
  }
  g +
    geom_point(data = d, mapping = mapping, size = 3) +
    colour_scale +
    labs(title = title,
         x = sprintf("PC 1 (%.1f%%)", p$variance[1]),
         y = sprintf("PC 2 (%.1f%%)", p$variance[2]),
         color = colour_name) +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_blank(),
          panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
          axis.line = element_blank(),
          legend.position = "right")
}

# correlation heatmap (tiles = coefficient, text = significance symbol)
plot_cor_tiles <- function(df, y, fill, fill_name) {
  ggplot(df, aes(x = Target, y = .data[[y]], fill = .data[[fill]])) +
    geom_tile(color = "white") +
    geom_text(aes(label = sig), color = "black", size = 5) +
    scale_fill_gradient2(name = fill_name, limits = c(-1, 1),
                         low = col_purple, mid = "white", high = "#C906AE",
                         na.value = "grey90") +
    labs(x = NULL, y = NULL) +
    theme_classic(base_size = 14) +
    theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
          axis.ticks = element_blank(),
          legend.position = "bottom") +
    coord_equal()
}

sig_symbol <- function(p, trend = FALSE) {
  case_when(p < 0.001 ~ "***",
            p < 0.01  ~ "**",
            p < 0.05  ~ "*",
            trend & p < 0.1 ~ "+",
            TRUE ~ "")
}

# heatmap annotation colours
annotation_colors <- list(Diagnosis = c("ALS" = col_orange, "CTRL" = col_purple),
                          Tears     = c("basal" = col_purple, "reflex" = "#00AFBB"))
