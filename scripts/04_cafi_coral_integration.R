#!/usr/bin/env Rscript
# ==============================================================================
# CAFI-Coral Integration Analysis
# Stier et al. 2025 - Habitat Quantity and Community Assembly
#
# Generates: Figure 5, Figure 6, Table S2
#
# This script analyzes feedbacks between CAFI communities and coral performance:
# 1. PCA of CAFI community composition
# 2. Relationship between CAFI PC1 and Coral PC1
# 3. Species-level correlations with coral performance
# ==============================================================================

set.seed(1234)

# Load packages ----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(lme4)        # Mixed models
  library(lmerTest)
  library(vegan)
  library(patchwork)
  library(ggrepel)
  library(corrplot)    # Correlation heatmaps
})

# Setup directories ------------------------------------------------------------
FIG_DIR <- here("output", "figures")
TAB_DIR <- here("output", "tables")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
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
      plot.title = element_text(face = "bold", hjust = 0, size = 12)
    )
}

cols_trt <- c("1" = "#FFD92F", "3" = "#8DA0CB", "6" = "#66C2A5")

cat("\n=======================================================================\n")
cat("  CAFI-CORAL INTEGRATION ANALYSIS\n")
cat("=======================================================================\n\n")

# 1. LOAD DATA =================================================================

cat("Loading data...\n")

# CAFI data
cafi_raw <- read_csv(
  here("data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv"),
  show_col_types = FALSE
) %>%
  filter(!is.na(coral_id), !is.na(species), !is.na(count))

# Metadata
metadata <- read_csv(
  here("data/MRB Amount/coral_id_position_treatment.csv"),
  show_col_types = FALSE
) %>%
  mutate(
    reef_id = str_extract(position, "^[0-9]-[0-9]+"),  # Extract reef ID from position
    treatment = factor(treatment, levels = c("1", "3", "6"))
  ) %>%
  dplyr::select(coral_id, treatment, reef_id)

# Coral performance PCA scores (from script 03)
if (file.exists(here("output/tables/coral_performance_pca_scores.csv"))) {
  coral_pca <- read_csv(here("output/tables/coral_performance_pca_scores.csv"),
                       show_col_types = FALSE) %>%
    dplyr::select(coral_id, coral_PC1 = PC1)
} else {
  stop("Run 03_coral_performance.R first to generate PCA scores")
}

# Physiology data (for species-level correlations)
physio <- read_csv(
  here("data/MRB Amount/1. amount_master_phys_data_v5.csv"),
  show_col_types = FALSE
) %>%
  dplyr::select(coral_id, protein_mg_cm2, carb_mg_cm2, zoox_cells_cm2, afdw_mg_cm2)

# Growth data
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
  dplyr::select(coral_id, volume_cm3_2021 = `Volume (cm^3)`)

growth_data <- coral_2019 %>%
  left_join(coral_2021, by = "coral_id") %>%
  mutate(
    delta_volume = volume_cm3_2021 - volume_cm3_2019,
    size_corrected_growth = residuals(lm(delta_volume ~ surface_area_cm2_2019,
                                        data = ., na.action = na.exclude))
  ) %>%
  dplyr::select(coral_id, size_corrected_growth)

# Aggregate CAFI to coral level
cafi_data <- cafi_raw %>%
  group_by(coral_id, species) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop")

cat("✓ Data loaded\n\n")

# 2. CAFI COMMUNITY PCA ========================================================

cat("Running PCA on CAFI community composition...\n")

# Filter species (≥10 individuals on ≥10 corals)
species_filter <- cafi_data %>%
  group_by(species) %>%
  summarise(
    total = sum(count),
    n_corals = sum(count > 0),
    .groups = "drop"
  ) %>%
  filter(total >= 10, n_corals >= 10) %>%
  pull(species)

cat("  - Using", length(species_filter), "species\n")

# Create community matrix
comm_matrix_raw <- cafi_data %>%
  filter(species %in% species_filter) %>%
  pivot_wider(names_from = species, values_from = count,
              values_fill = 0, id_cols = coral_id) %>%
  column_to_rownames("coral_id") %>%
  as.matrix()

# Square-root transformation + center/scale
comm_matrix_trans <- sqrt(comm_matrix_raw)
comm_matrix_scaled <- scale(comm_matrix_trans, center = TRUE, scale = TRUE)

# PCA
cafi_pca <- prcomp(comm_matrix_scaled, scale. = FALSE)  # Already scaled
variance_exp <- summary(cafi_pca)$importance[2, ] * 100

cat("✓ CAFI PCA complete\n")
cat("  - PC1:", round(variance_exp[1], 1), "% variance\n\n")

# Extract scores
cafi_pca_scores <- as.data.frame(cafi_pca$x) %>%
  rownames_to_column("coral_id") %>%
  dplyr::select(coral_id, cafi_PC1 = PC1) %>%
  left_join(metadata, by = "coral_id")

# Extract loadings
cafi_loadings <- as.data.frame(cafi_pca$rotation[, 1:2]) %>%
  rownames_to_column("species") %>%
  arrange(desc(abs(PC1)))

# 3. INTEGRATE CAFI AND CORAL DATA =============================================

cat("Integrating CAFI and coral performance...\n")

integrated_data <- cafi_pca_scores %>%
  inner_join(coral_pca, by = "coral_id")
  # Note: cafi_pca_scores already has treatment and reef_id from metadata join above

cat("✓", nrow(integrated_data), "corals with both CAFI and performance data\n\n")

# 4. TEST CAFI-CORAL RELATIONSHIP ==============================================

cat("Testing relationship between CAFI PC1 and Coral PC1...\n")

# Mixed-effects model: Coral PC1 ~ CAFI PC1 + (1|reef_id)
mod_integration <- lmer(coral_PC1 ~ cafi_PC1 + (1|reef_id),
                       data = integrated_data)

summary_mod <- summary(mod_integration)
cat("\nFixed effects:\n")
print(coef(summary_mod))

# Extract p-value
p_value <- coef(summary_mod)["cafi_PC1", "Pr(>|t|)"]
cat("\nCAFI PC1 effect on Coral PC1: p =", round(p_value, 4), "\n\n")

# 5. FIGURE 5: CAFI PC1 → CORAL PC1 ============================================

cat("Creating Figure 5...\n")

# Get fitted values
integrated_data$predicted <- predict(mod_integration, re.form = NA)  # Population-level

fig5 <- ggplot(integrated_data, aes(x = cafi_PC1, y = coral_PC1)) +
  # Points colored by treatment
  geom_point(aes(fill = treatment), size = 3, alpha = 0.7,
             shape = 21, color = "black", stroke = 0.5) +
  # Population-level fitted line
  geom_line(aes(y = predicted), color = "black", linewidth = 1.2) +
  scale_fill_manual(values = cols_trt,
                   name = "Coral colonies\nper patch") +
  labs(x = paste0("CAFI Community PC1 (", round(variance_exp[1], 1), "% variance)"),
       y = "Coral Performance PC1",
       title = "CAFI community composition predicts coral performance",
       subtitle = paste0("Mixed model: β = ",
                        round(coef(summary_mod)["cafi_PC1", "Estimate"], 3),
                        ", p = ", format.pval(p_value, digits = 2))) +
  theme_pub() +
  theme(legend.position = "right")

ggsave(file.path(FIG_DIR, "Figure5.pdf"), fig5,
       width = 7, height = 5.5, units = "in")
ggsave(file.path(FIG_DIR, "Figure5.png"), fig5,
       width = 7, height = 5.5, units = "in", dpi = 300)

cat("✓ Figure 5 saved\n\n")

# 6. SPECIES-LEVEL CORRELATIONS ================================================

cat("Calculating species-level correlations with coral performance...\n")

# Merge species abundances with coral performance traits
species_coral_data <- cafi_data %>%
  filter(species %in% species_filter) %>%
  pivot_wider(names_from = species, values_from = count,
              values_fill = 0, id_cols = coral_id) %>%
  inner_join(physio, by = "coral_id") %>%
  inner_join(growth_data, by = "coral_id") %>%
  filter(complete.cases(.))

# Calculate correlations (sqrt-transformed abundances vs. each trait)
trait_cols <- c("protein_mg_cm2", "carb_mg_cm2", "zoox_cells_cm2",
               "afdw_mg_cm2", "size_corrected_growth")

cor_results <- map_dfr(species_filter, function(sp) {
  # Square-root transform abundance
  sp_abund <- sqrt(species_coral_data[[sp]])

  # Correlations with each trait
  cors <- map_dbl(trait_cols, function(trait) {
    cor(sp_abund, species_coral_data[[trait]], use = "complete.obs")
  })

  tibble(
    species = sp,
    protein = cors[1],
    carbohydrate = cors[2],
    zooxanthellae = cors[3],
    tissue_biomass = cors[4],
    growth = cors[5],
    mean_abs_cor = mean(abs(cors))
  )
})

# Save Table S2
write_csv(cor_results,
          file.path(TAB_DIR, "TableS2_species_correlations.csv"))

cat("✓ Table S2 saved\n\n")

# 7. FIGURE 6: SPECIES CORRELATIONS WITH CORAL TRAITS ==========================

cat("Creating Figure 6...\n")

# Select top species by mean absolute correlation
top_species <- cor_results %>%
  arrange(desc(mean_abs_cor)) %>%
  slice_head(n = 20)

# Prepare data for heatmap
cor_matrix <- top_species %>%
  dplyr::select(species, protein, carbohydrate, zooxanthellae, tissue_biomass, growth) %>%
  tibble::column_to_rownames("species") %>%
  as.matrix()

# Create heatmap
png(file.path(FIG_DIR, "Figure6.png"), width = 8, height = 10,
    units = "in", res = 300)

corrplot(t(cor_matrix),
         method = "color",
         col = colorRampPalette(c("#d73027", "white", "#4575b4"))(200),
         tl.col = "black",
         tl.srt = 45,
         tl.cex = 0.8,
         cl.cex = 0.8,
         addCoef.col = "black",
         number.cex = 0.6,
         mar = c(0, 0, 2, 0),
         title = "Species correlations with coral performance traits\n(Top 20 species by mean |r|)")

dev.off()

# Save PDF version
pdf(file.path(FIG_DIR, "Figure6.pdf"), width = 8, height = 10)
corrplot(t(cor_matrix),
         method = "color",
         col = colorRampPalette(c("#d73027", "white", "#4575b4"))(200),
         tl.col = "black",
         tl.srt = 45,
         tl.cex = 0.8,
         cl.cex = 0.8,
         addCoef.col = "black",
         number.cex = 0.6,
         mar = c(0, 0, 2, 0),
         title = "Species correlations with coral performance traits\n(Top 20 species by mean |r|)")
dev.off()

cat("✓ Figure 6 saved\n\n")

# 8. SAVE ADDITIONAL RESULTS ===================================================

# CAFI PCA scores
write_csv(cafi_pca_scores,
          file.path(TAB_DIR, "cafi_community_pca_scores.csv"))

# CAFI PC1 loadings (top 30 species)
write_csv(cafi_loadings %>% slice_head(n = 30),
          file.path(TAB_DIR, "cafi_pc1_loadings_top30.csv"))

cat("=======================================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("=======================================================================\n")
cat("\nKey Results:\n")
cat("  - CAFI PC1 → Coral PC1: β =",
    round(coef(summary_mod)["cafi_PC1", "Estimate"], 3),
    ", p =", round(p_value, 4), "\n")
cat("  - Species analyzed:", nrow(cor_results), "\n")
cat("\nOutputs saved to:\n")
cat("  - ", file.path(FIG_DIR, "Figure5.pdf/png"), "\n", sep = "")
cat("  - ", file.path(FIG_DIR, "Figure6.pdf/png"), "\n", sep = "")
cat("  - ", file.path(TAB_DIR, "TableS2_species_correlations.csv"), "\n", sep = "")
cat("\n")
