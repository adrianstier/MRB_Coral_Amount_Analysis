#!/usr/bin/env Rscript
# ==============================================================================
# Coral Performance Analysis
# Stier et al. 2025 - Habitat Quantity and Community Assembly
#
# Generates: Figure 4, Figure S1, Table S1
#
# This script analyzes how coral colony density affects coral performance:
# 1. Growth (photogrammetry-based volume change)
# 2. Physiology (protein, carbohydrate, zooxanthellae, tissue biomass)
# 3. Multivariate performance (PCA)
# ==============================================================================

set.seed(1234)

# Load packages ----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(lme4)        # Mixed models
  library(lmerTest)    # p-values for lmer
  library(emmeans)     # Contrasts
  library(patchwork)
  library(ggrepel)
})

# Setup directories ------------------------------------------------------------
FIG_DIR <- here("output", "figures")
SUP_DIR <- here("output", "figures", "supplemental")
TAB_DIR <- here("output", "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SUP_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(TAB_DIR, recursive = TRUE, showWarnings = FALSE)

# Publication theme ------------------------------------------------------------
theme_pub <- function(base_size = 11) {
  theme_classic(base_size = base_size) +
    theme(
      panel.border = element_rect(colour = "black", linewidth = 0.6, fill = NA),
      axis.ticks.length = unit(2.5, "mm"),
      axis.text = element_text(colour = "black", size = 10),
      axis.title = element_text(face = "bold", size = 11),
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      strip.background = element_rect(fill = "grey92", colour = "black", linewidth = 0.5),
      strip.text = element_text(face = "bold"),
      plot.title = element_text(face = "bold", hjust = 0, size = 11)
    )
}

# Color palette
cols_trt <- c("1" = "#FFD92F", "3" = "#8DA0CB", "6" = "#66C2A5")

cat("\n=======================================================================\n")
cat("  CORAL PERFORMANCE ANALYSIS\n")
cat("=======================================================================\n\n")

# 1. LOAD AND PREPARE DATA =====================================================

cat("Loading coral performance data...\n")

# Treatment metadata
metadata <- read_csv(
  here("data/MRB Amount/coral_id_position_treatment.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    reef_id = str_extract(position, "^[0-9]-[0-9]+"),  # Extract reef ID from position
    treatment = factor(treatment, levels = c("1", "3", "6"))
  ) %>%
  dplyr::select(coral_id, treatment, position, reef_id)

# Photogrammetry data (2019 and 2021)
# Note: Use Version 1 and closed models (standard measurements)
coral_2019 <- read_csv(
  here("data/MRB Amount/MRB_2019_200K_mesh_measure.csv"),
  show_col_types = FALSE
) %>%
  filter(Version == 1, Issues_with_model == "no") %>%
  mutate(
    # Extract coral_id from Chunk column: "1-1 (FE-POC61)" -> "FE-POC61"
    coral_id = str_extract(Chunk, "(?<=\\()FE-POC[0-9]+(?=\\))")
  ) %>%
  # Keep only closed models (remove duplicates)
  filter(str_detect(Model, "_closed_")) %>%
  dplyr::select(coral_id, volume_cm3_2019 = `Volume (cm^3)`,
         surface_area_cm2_2019 = `Surface Area (cm^2)`)

coral_2021 <- read_csv(
  here("data/MRB Amount/MRB_May_2021_200K_mesh_measure.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    # Extract coral_id from Chunk column
    coral_id = str_extract(Chunk, "(?<=\\()FE-POC[0-9]+(?=\\))")
  ) %>%
  # Keep only closed models (remove duplicates)
  filter(str_detect(Model, "_closed_")) %>%
  # Remove exact duplicates
  distinct(coral_id, .keep_all = TRUE) %>%
  dplyr::select(coral_id, volume_cm3_2021 = `Volume (cm^3)`,
         surface_area_cm2_2021 = `Surface Area (cm^2)`)

# Physiology data
physio_raw <- read_csv(
  here("data/MRB Amount/1. amount_master_phys_data_v5.csv"),
  show_col_types = FALSE
) %>%
  dplyr::select(coral_id, protein_mg_cm2, carb_mg_cm2, zoox_cells_cm2, afdw_mg_cm2)

# Combine all coral data
coral_data <- metadata %>%
  left_join(coral_2019, by = "coral_id") %>%
  left_join(coral_2021, by = "coral_id") %>%
  left_join(physio_raw, by = "coral_id") %>%
  # Calculate growth metrics
  mutate(
    delta_volume = volume_cm3_2021 - volume_cm3_2019,
    volume_growth_rate = delta_volume / volume_cm3_2019,
    # Size-corrected growth (residuals from volume ~ surface area)
    size_corrected_growth = residuals(lm(delta_volume ~ surface_area_cm2_2019,
                                         data = ., na.action = na.exclude))
  ) %>%
  # Remove corals with missing or negative growth (mortality/errors)
  filter(!is.na(delta_volume), delta_volume > 0) %>%
  # Remove corals missing physiology
  filter(!is.na(protein_mg_cm2), !is.na(carb_mg_cm2),
         !is.na(zoox_cells_cm2), !is.na(afdw_mg_cm2))

cat("✓ Data loaded:", nrow(coral_data), "coral colonies with complete data\n\n")

# 2. UNIVARIATE TREATMENT EFFECTS ==============================================

cat("Testing treatment effects on individual metrics...\n\n")

# Metrics to test
metrics <- c("protein_mg_cm2", "carb_mg_cm2", "zoox_cells_cm2",
             "afdw_mg_cm2", "size_corrected_growth")

metric_labels <- c(
  "Protein (mg/cm²)",
  "Carbohydrate (mg/cm²)",
  "Zooxanthellae (cells/cm²)",
  "Tissue biomass (mg/cm²)",
  "Size-corrected growth (cm³)"
)

# Fit mixed models for each metric (reef as random effect)
univariate_results <- map_dfr(seq_along(metrics), function(i) {
  metric <- metrics[i]
  label <- metric_labels[i]

  # Formula: metric ~ treatment + (1|reef_id)
  formula_str <- paste(metric, "~ treatment + (1|reef_id)")

  # Fit model
  mod <- lmer(as.formula(formula_str), data = coral_data)

  # Type III ANOVA
  anova_result <- anova(mod, type = 3)

  # Extract treatment effect
  tibble(
    metric = label,
    metric_code = metric,
    F_statistic = anova_result$`F value`[2],
    num_df = anova_result$NumDF[2],
    denom_df = anova_result$DenDF[2],
    p_value = anova_result$`Pr(>F)`[2]
  )
})

# Add significance stars
univariate_results <- univariate_results %>%
  mutate(
    sig = case_when(
      p_value < 0.001 ~ "***",
      p_value < 0.01 ~ "**",
      p_value < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

print(univariate_results)
cat("\n")

# Save Table S1
write_csv(univariate_results,
          file.path(TAB_DIR, "TableS1_treatment_effects.csv"))

cat("✓ Table S1 saved\n\n")

# 3. MULTIVARIATE PERFORMANCE (PCA) ============================================

cat("Running PCA on coral performance metrics...\n")

# Create matrix for PCA (scale and center)
pca_vars <- c("protein_mg_cm2", "carb_mg_cm2", "zoox_cells_cm2",
              "afdw_mg_cm2", "size_corrected_growth")

pca_data <- coral_data %>%
  dplyr::select(coral_id, all_of(pca_vars)) %>%
  column_to_rownames("coral_id")

# Run PCA
pca_result <- prcomp(pca_data, scale. = TRUE, center = TRUE)

# Variance explained
variance_explained <- summary(pca_result)$importance[2, ] * 100

cat("✓ PCA complete\n")
cat("  - PC1 explains", round(variance_explained[1], 1), "% of variance\n")
cat("  - PC2 explains", round(variance_explained[2], 1), "% of variance\n\n")

# Extract scores
pca_scores <- as.data.frame(pca_result$x) %>%
  rownames_to_column("coral_id") %>%
  left_join(coral_data %>% dplyr::select(coral_id, treatment, reef_id), by = "coral_id")

# Extract loadings
pca_loadings <- as.data.frame(pca_result$rotation) %>%
  rownames_to_column("variable") %>%
  mutate(variable_label = metric_labels)

# Test treatment effect on PC1
mod_pc1 <- lmer(PC1 ~ treatment + (1|reef_id), data = pca_scores)
anova_pc1 <- anova(mod_pc1, type = 3)

cat("Treatment effect on PC1:\n")
cat("  χ² =", round(anova_pc1$`F value`[2] * anova_pc1$NumDF[2], 2),
    ", p =", round(anova_pc1$`Pr(>F)`[2], 3), "\n\n")

# 4. FIGURE 4: CORAL PERFORMANCE PCA ===========================================

cat("Creating Figure 4...\n")

# Panel A: PC1 scores by treatment
p4a <- ggplot(pca_scores, aes(x = treatment, y = PC1, fill = treatment)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(x = "Coral colonies per patch",
       y = paste0("PC1 (", round(variance_explained[1], 1), "% variance)"),
       title = "A) Coral Performance") +
  theme_pub()

# Panel B: Loadings plot
p4b <- ggplot(pca_loadings, aes(x = PC1, y = PC2)) +
  geom_segment(aes(xend = 0, yend = 0),
               arrow = arrow(length = unit(0.3, "cm"), type = "closed"),
               linewidth = 1, color = "gray30") +
  geom_text_repel(aes(label = variable_label),
                  size = 3.5, fontface = "bold", box.padding = 0.5) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray60") +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray60") +
  labs(x = paste0("PC1 (", round(variance_explained[1], 1), "%)"),
       y = paste0("PC2 (", round(variance_explained[2], 1), "%)"),
       title = "B) Variable Loadings") +
  coord_fixed() +
  theme_pub()

# Combine panels
fig4 <- p4a + p4b + plot_layout(nrow = 1, widths = c(1, 1.2))

# Save Figure 4
ggsave(file.path(FIG_DIR, "Figure4.pdf"), fig4,
       width = 10, height = 4.5, units = "in")
ggsave(file.path(FIG_DIR, "Figure4.png"), fig4,
       width = 10, height = 4.5, units = "in", dpi = 300)

cat("✓ Figure 4 saved\n\n")

# 5. FIGURE S1: INDIVIDUAL METRICS =============================================

cat("Creating Figure S1...\n")

# Prepare data for faceting
metrics_long <- coral_data %>%
  dplyr::select(coral_id, treatment, all_of(metrics)) %>%
  pivot_longer(cols = all_of(metrics),
               names_to = "metric_code",
               values_to = "value") %>%
  left_join(
    tibble(metric_code = metrics, metric_label = metric_labels),
    by = "metric_code"
  ) %>%
  mutate(metric_label = factor(metric_label, levels = metric_labels))

figs1 <- ggplot(metrics_long, aes(x = treatment, y = value, fill = treatment)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1) +
  scale_fill_manual(values = cols_trt, guide = "none") +
  facet_wrap(~ metric_label, scales = "free_y", ncol = 3) +
  labs(x = "Coral colonies per patch", y = "Value") +
  theme_pub() +
  theme(strip.text = element_text(size = 9))

# Save Figure S1
ggsave(file.path(SUP_DIR, "FigureS1.pdf"), figs1,
       width = 10, height = 6, units = "in")
ggsave(file.path(SUP_DIR, "FigureS1.png"), figs1,
       width = 10, height = 6, units = "in", dpi = 300)

cat("✓ Figure S1 saved\n\n")

# 6. SAVE RESULTS ==============================================================

# PCA scores
write_csv(pca_scores,
          file.path(TAB_DIR, "coral_performance_pca_scores.csv"))

# PCA loadings
write_csv(pca_loadings,
          file.path(TAB_DIR, "coral_performance_pca_loadings.csv"))

cat("=======================================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("=======================================================================\n")
cat("\nKey Results:\n")
cat("  - Carbohydrate: F =", round(univariate_results$F_statistic[2], 2),
    ", p =", round(univariate_results$p_value[2], 3),
    univariate_results$sig[2], "\n")
cat("  - Multivariate PC1: χ² =", round(anova_pc1$`F value`[2] * anova_pc1$NumDF[2], 2),
    ", p =", round(anova_pc1$`Pr(>F)`[2], 3), "\n")
cat("\nOutputs saved to:\n")
cat("  - ", file.path(FIG_DIR, "Figure4.pdf/png"), "\n", sep = "")
cat("  - ", file.path(SUP_DIR, "FigureS1.pdf/png"), "\n", sep = "")
cat("  - ", file.path(TAB_DIR, "TableS1_treatment_effects.csv"), "\n", sep = "")
cat("\n")
