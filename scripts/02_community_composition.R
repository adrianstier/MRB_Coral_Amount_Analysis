#!/usr/bin/env Rscript
# ==============================================================================
# CAFI Community Composition Analysis
# Stier et al. 2025 - Habitat Quantity and Community Assembly
#
# Generates: Figure 3
#
# This script analyzes how coral colony number affects community composition:
# 1. NMDS ordination (non-metric multidimensional scaling)
# 2. PERMANOVA (permutational multivariate ANOVA)
# 3. Visualization of compositional divergence
# ==============================================================================

set.seed(1234)

# Load packages ----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(vegan)       # NMDS, PERMANOVA
  library(ggrepel)     # text labels
  library(patchwork)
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

# Color palette
cols_trt <- c("1" = "#FFD92F", "3" = "#8DA0CB", "6" = "#66C2A5")

cat("\n=======================================================================\n")
cat("  COMMUNITY COMPOSITION ANALYSIS\n")
cat("=======================================================================\n\n")

# 1. LOAD AND PREPARE DATA =====================================================

cat("Loading CAFI data...\n")

# CAFI abundance data
cafi_raw <- read_csv(
  here("data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv"),
  show_col_types = FALSE
) %>%
  filter(!is.na(coral_id), !is.na(species), !is.na(count))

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

# Aggregate to coral-level
cafi_data <- cafi_raw %>%
  group_by(coral_id, species) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  left_join(metadata, by = "coral_id")

cat("✓ Data loaded:", n_distinct(cafi_data$species), "species from",
    n_distinct(cafi_data$coral_id), "coral colonies\n\n")

# 2. CREATE COMMUNITY MATRIX ===================================================

cat("Creating community matrix...\n")

# Species filter: keep species with ≥10 total individuals across ≥10 corals
species_to_keep <- cafi_data %>%
  group_by(species) %>%
  summarise(
    total_count = sum(count),
    n_corals = sum(count > 0),
    .groups = "drop"
  ) %>%
  filter(total_count >= 10, n_corals >= 10) %>%
  pull(species)

cat("  - Filtering to", length(species_to_keep),
    "species (≥10 individuals on ≥10 corals)\n")

# Create filtered community matrix
comm_matrix_raw <- cafi_data %>%
  filter(species %in% species_to_keep) %>%
  dplyr::select(coral_id, species, count) %>%
  pivot_wider(names_from = species, values_from = count,
              values_fill = 0, id_cols = coral_id) %>%
  column_to_rownames("coral_id") %>%
  as.matrix()

# Square-root transformation (reduces influence of abundant species)
comm_matrix <- sqrt(comm_matrix_raw)

# Get metadata for retained corals
sample_metadata <- metadata %>%
  filter(coral_id %in% rownames(comm_matrix)) %>%
  arrange(match(coral_id, rownames(comm_matrix)))

cat("✓ Community matrix:", nrow(comm_matrix), "corals ×",
    ncol(comm_matrix), "species\n\n")

# 3. NMDS ORDINATION ===========================================================

cat("Running NMDS ordination (Gower distance)...\n")

# Calculate Gower dissimilarity (good for ecological data)
dist_gower <- vegdist(comm_matrix, method = "gower")

# NMDS with k=2 dimensions
set.seed(123)
nmds_result <- metaMDS(dist_gower, k = 2, trymax = 100, autotransform = FALSE)

cat("✓ NMDS converged\n")
cat("  - Stress:", round(nmds_result$stress, 4), "\n")
cat("  - Dimensions: 2\n\n")

# Extract scores
nmds_scores <- as.data.frame(scores(nmds_result, display = "sites")) %>%
  rownames_to_column("coral_id") %>%
  left_join(sample_metadata, by = "coral_id")

# Calculate centroids by treatment
nmds_centroids <- nmds_scores %>%
  group_by(treatment) %>%
  summarise(
    NMDS1 = mean(NMDS1),
    NMDS2 = mean(NMDS2),
    .groups = "drop"
  )

# 4. PERMANOVA =================================================================

cat("Running PERMANOVA...\n")

# PERMANOVA testing treatment effect on composition
permanova_result <- adonis2(
  dist_gower ~ treatment,
  data = sample_metadata,
  permutations = 999,
  method = "gower"
)

cat("✓ PERMANOVA complete\n")
print(permanova_result)
cat("\n")

# Test for dispersion differences (assumption check)
permdisp_result <- betadisper(dist_gower, sample_metadata$treatment)
permdisp_test <- permutest(permdisp_result, pairwise = TRUE, permutations = 999)

cat("PERMDISP (dispersion test):\n")
cat("  F =", round(permdisp_test$tab$F[1], 3),
    ", p =", round(permdisp_test$tab$`Pr(>F)`[1], 3), "\n\n")

# 5. FIGURE 3: NMDS ORDINATION =================================================

cat("Creating Figure 3...\n")

# Calculate 95% confidence ellipses for each treatment
ellipse_data <- nmds_scores %>%
  group_by(treatment) %>%
  do({
    if (nrow(.) > 2) {  # Need at least 3 points for ellipse
      el <- vegan:::veganCovEllipse(
        cov.wt(.[, c("NMDS1", "NMDS2")],
               wt = rep(1, nrow(.)))$cov,
        center = c(mean(.$NMDS1), mean(.$NMDS2)),
        scale = 2  # ~95% CI
      )
      data.frame(el, treatment = unique(.$treatment))
    } else {
      data.frame(NMDS1 = numeric(0), NMDS2 = numeric(0),
                 treatment = character(0))
    }
  }) %>%
  ungroup()

fig3 <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2)) +
  # 95% confidence ellipses
  geom_polygon(data = ellipse_data,
               aes(fill = treatment, color = treatment),
               alpha = 0.2, linewidth = 1, show.legend = FALSE) +
  # Individual points
  geom_point(aes(fill = treatment, shape = treatment),
             size = 3, alpha = 0.7) +
  # Centroids
  geom_point(data = nmds_centroids, aes(fill = treatment),
             size = 6, shape = 23, color = "black", stroke = 1.5) +
  # Treatment labels
  geom_text_repel(data = nmds_centroids,
                  aes(label = paste(treatment, "coral")),
                  size = 4, fontface = "bold",
                  box.padding = 1, point.padding = 0.5) +
  scale_fill_manual(values = cols_trt, name = "Coral colonies\nper patch") +
  scale_color_manual(values = cols_trt, guide = "none") +
  scale_shape_manual(values = c(21, 22, 24),
                    name = "Coral colonies\nper patch") +
  labs(x = "NMDS1", y = "NMDS2",
       title = "Community composition divergence across coral density",
       subtitle = paste0("Stress = ", round(nmds_result$stress, 3),
                        " | PERMANOVA: F = ", round(permanova_result$F[1], 2),
                        ", R² = ", round(permanova_result$R2[1], 3),
                        ", p = ", format.pval(permanova_result$`Pr(>F)`[1], digits = 3))) +
  coord_fixed() +  # Equal aspect ratio
  theme_pub() +
  theme(legend.position = "right")

# Save Figure 3
ggsave(file.path(FIG_DIR, "Figure3.pdf"), fig3,
       width = 8, height = 6, units = "in")
ggsave(file.path(FIG_DIR, "Figure3.png"), fig3,
       width = 8, height = 6, units = "in", dpi = 300)

cat("✓ Figure 3 saved\n\n")

# 6. SAVE RESULTS ==============================================================

# NMDS scores
write_csv(nmds_scores,
          file.path(TAB_DIR, "nmds_scores.csv"))

# PERMANOVA results
permanova_summary <- tibble(
  term = rownames(permanova_result),
  Df = permanova_result$Df,
  SumOfSqs = permanova_result$SumOfSqs,
  R2 = permanova_result$R2,
  F_statistic = permanova_result$F,
  p_value = permanova_result$`Pr(>F)`
)

write_csv(permanova_summary,
          file.path(TAB_DIR, "permanova_results.csv"))

cat("=======================================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("=======================================================================\n")
cat("\nKey Results:\n")
cat("  - PERMANOVA: F =", round(permanova_result$F[1], 2),
    ", R² =", round(permanova_result$R2[1], 3),
    ", p =", format.pval(permanova_result$`Pr(>F)`[1], digits = 3), "\n")
cat("  - NMDS stress:", round(nmds_result$stress, 3), "\n")
cat("\nOutputs saved to:\n")
cat("  - ", file.path(FIG_DIR, "Figure3.pdf/png"), "\n", sep = "")
cat("  - ", file.path(TAB_DIR, "nmds_scores.csv"), "\n", sep = "")
cat("  - ", file.path(TAB_DIR, "permanova_results.csv"), "\n", sep = "")
cat("\n")
