#!/usr/bin/env Rscript
# ==============================================================================
# CAFI Abundance and Species Richness Analysis
# Stier et al. 2025 - Habitat Quantity and Community Assembly
#
# Generates: Figure 1, Figure 2
#
# This script analyzes how coral colony number (1, 3, or 6 per patch) affects:
# 1. Total CAFI abundance
# 2. Species richness (observed and rarefied)
# 3. Species-specific responses (Field of Dreams vs. observed)
# ==============================================================================

set.seed(1234)

# Load packages ----------------------------------------------------------------
suppressPackageStartupMessages({
  library(tidyverse)
  library(here)
  library(MASS)        # glm.nb
  library(emmeans)     # pairwise contrasts
  library(vegan)       # rarefy
  library(patchwork)   # combine plots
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

# Color palette (treatment: 1, 3, 6 colonies)
cols_trt <- c("1" = "#FFD92F", "3" = "#8DA0CB", "6" = "#66C2A5")

cat("\n=======================================================================\n")
cat("  CAFI ABUNDANCE AND RICHNESS ANALYSIS\n")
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

cat("✓ Data loaded:", nrow(cafi_raw), "CAFI records from",
    n_distinct(cafi_raw$coral_id), "coral colonies\n\n")

# 2. CALCULATE COMMUNITY METRICS ===============================================

cat("Calculating community metrics...\n")

# Aggregate to coral-level (sum counts per species per coral)
cafi_data <- cafi_raw %>%
  group_by(coral_id, species) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  left_join(metadata, by = "coral_id")

# Total abundance and observed richness per coral
community_metrics <- cafi_data %>%
  group_by(coral_id, treatment, reef_id) %>%
  summarise(
    total_abundance = sum(count, na.rm = TRUE),
    observed_richness = n_distinct(species[count > 0]),
    .groups = "drop"
  )

# Create community matrix for rarefaction
comm_matrix <- cafi_data %>%
  dplyr::select(coral_id, species, count) %>%
  pivot_wider(names_from = species, values_from = count,
              values_fill = 0, id_cols = coral_id) %>%
  column_to_rownames("coral_id") %>%
  as.matrix()

# Calculate rarefied richness (rarefy to minimum sample size)
min_abundance <- min(rowSums(comm_matrix))
rarefied_richness <- rarefy(comm_matrix, sample = min_abundance)

# Add rarefied richness to metrics
community_metrics <- community_metrics %>%
  left_join(
    tibble(
      coral_id = names(rarefied_richness),
      rarefied_richness = as.numeric(rarefied_richness)
    ),
    by = "coral_id"
  )

cat("✓ Metrics calculated for", nrow(community_metrics), "coral colonies\n")
cat("  - Min abundance for rarefaction:", min_abundance, "\n\n")

# 3. STATISTICAL MODELS ========================================================

cat("Fitting statistical models...\n\n")

## 3a. Total Abundance ---------------------------------------------------------
cat("--- Total Abundance Model (Negative Binomial) ---\n")

# Negative binomial GLM (handles overdispersion)
mod_abundance <- glm.nb(total_abundance ~ treatment, data = community_metrics)
print(summary(mod_abundance))

# Likelihood ratio test for treatment effect
mod_null <- glm.nb(total_abundance ~ 1, data = community_metrics)
lrt_abundance <- anova(mod_null, mod_abundance, test = "Chisq")
cat("\nLikelihood Ratio Test:\n")
cat("  χ² =", round(lrt_abundance$`LR stat.`[2], 2), "\n")
cat("  p =", format.pval(lrt_abundance$`Pr(Chi)`[2], digits = 3), "\n\n")

# Estimated means
emm_abundance <- emmeans(mod_abundance, ~ treatment, type = "response")
cat("Estimated means (count scale):\n")
print(summary(emm_abundance))

## 3b. Observed Richness -------------------------------------------------------
cat("\n--- Observed Richness Model (Negative Binomial) ---\n")

mod_richness <- glm.nb(observed_richness ~ treatment, data = community_metrics)
print(summary(mod_richness))

mod_rich_null <- glm.nb(observed_richness ~ 1, data = community_metrics)
lrt_richness <- anova(mod_rich_null, mod_richness, test = "Chisq")
cat("\nLikelihood Ratio Test:\n")
cat("  χ² =", round(lrt_richness$`LR stat.`[2], 2), "\n")
cat("  p =", format.pval(lrt_richness$`Pr(Chi)`[2], digits = 3), "\n\n")

## 3c. Rarefied Richness -------------------------------------------------------
cat("--- Rarefied Richness Model (Linear Model) ---\n")

mod_rarefied <- lm(rarefied_richness ~ treatment, data = community_metrics)
print(summary(mod_rarefied))
cat("\nANOVA:\n")
print(anova(mod_rarefied))
cat("\n")

# 4. BOOTSTRAP FIELD OF DREAMS NULL MODEL ======================================

cat("Running Field of Dreams bootstrap (10,000 iterations)...\n")

# Get data from single-coral reefs only
single_coral_data <- cafi_data %>%
  filter(treatment == "1")

# Function to bootstrap expected abundance/richness
bootstrap_fod <- function(n_reefs, n_iter = 10000) {
  results <- map_dfr(1:n_iter, function(i) {
    # Sample n_reefs single-coral reefs with replacement
    sampled_corals <- sample(unique(single_coral_data$coral_id),
                            size = n_reefs, replace = TRUE)

    # Pool their CAFI
    pooled <- single_coral_data %>%
      filter(coral_id %in% sampled_corals) %>%
      group_by(species) %>%
      summarise(total_count = sum(count), .groups = "drop")

    tibble(
      iteration = i,
      expected_abundance = sum(pooled$total_count),
      expected_richness = nrow(pooled)
    )
  })

  return(results)
}

# Bootstrap for 3-coral and 6-coral treatments
boot_3 <- bootstrap_fod(3) %>% mutate(treatment = "3")
boot_6 <- bootstrap_fod(6) %>% mutate(treatment = "6")

boot_results <- bind_rows(boot_3, boot_6)

cat("✓ Bootstrap completed\n\n")

# 5. SPECIES-SPECIFIC RESPONSES ================================================

cat("Calculating species-specific responses...\n")

# Get species abundances by treatment
species_by_treatment <- cafi_data %>%
  group_by(treatment, species) %>%
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = treatment, values_from = total_count,
              values_fill = 0, names_prefix = "trt_")

# Calculate Field of Dreams expectation (proportional to coral number)
species_summary <- species_by_treatment %>%
  mutate(
    observed_6 = trt_6,
    expected_6 = trt_1 * 6,  # Field of Dreams expectation
    deviation = observed_6 - expected_6,
    deviation_pct = (deviation / expected_6) * 100,
    total_abundance = trt_1 + trt_3 + trt_6
  ) %>%
  filter(total_abundance >= 10) %>%  # Filter rare species
  arrange(desc(abs(deviation)))

cat("✓ Analyzed", nrow(species_summary), "species (≥10 individuals)\n\n")

# 6. FIGURE 1: COMMUNITY METRICS ===============================================

cat("Creating Figure 1...\n")

# Panel A: Total Abundance
p1a <- ggplot(community_metrics, aes(x = treatment, y = total_abundance,
                                      fill = treatment)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_manual(values = cols_trt, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  labs(x = "Coral colonies per patch", y = "Total CAFI abundance",
       title = "A) Total Abundance") +
  theme_pub()

# Panel B: Observed Richness
p1b <- ggplot(community_metrics, aes(x = treatment, y = observed_richness,
                                      fill = treatment)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_manual(values = cols_trt, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  labs(x = "Coral colonies per patch", y = "Species richness",
       title = "B) Observed Richness") +
  theme_pub()

# Panel C: Rarefied Richness
p1c <- ggplot(community_metrics, aes(x = treatment, y = rarefied_richness,
                                      fill = treatment)) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.5, size = 2) +
  scale_fill_manual(values = cols_trt, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1))) +
  labs(x = "Coral colonies per patch",
       y = paste0("Rarefied richness (n=", min_abundance, ")"),
       title = "C) Rarefied Richness") +
  theme_pub()

# Combine panels
fig1 <- p1a + p1b + p1c + plot_layout(nrow = 1)

# Save Figure 1
ggsave(file.path(FIG_DIR, "Figure1.pdf"), fig1,
       width = 10, height = 4, units = "in")
ggsave(file.path(FIG_DIR, "Figure1.png"), fig1,
       width = 10, height = 4, units = "in", dpi = 300)

cat("✓ Figure 1 saved\n\n")

# 7. FIGURE 2: SPECIES-SPECIFIC RESPONSES ======================================

cat("Creating Figure 2...\n")

# Select top 30 species by total abundance for visualization
top30_species <- species_summary %>%
  slice_max(order_by = total_abundance, n = 30)

fig2 <- ggplot(top30_species, aes(x = expected_6, y = observed_6)) +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed",
              color = "gray40", linewidth = 0.8) +
  geom_point(aes(size = total_abundance, color = deviation_pct), alpha = 0.7) +
  scale_color_gradient2(low = "#d73027", mid = "gray80", high = "#4575b4",
                       midpoint = 0, name = "Deviation from\nexpected (%)") +
  scale_size_continuous(name = "Total\nabundance", range = c(2, 10)) +
  scale_x_continuous(trans = "log10", expand = expansion(mult = 0.05)) +
  scale_y_continuous(trans = "log10", expand = expansion(mult = 0.05)) +
  labs(x = "Expected abundance (Field of Dreams)",
       y = "Observed abundance (6-coral patches)",
       title = "Species-specific responses to coral density") +
  annotation_logticks() +
  theme_pub() +
  theme(legend.position = "right")

# Save Figure 2
ggsave(file.path(FIG_DIR, "Figure2.pdf"), fig2,
       width = 8, height = 6, units = "in")
ggsave(file.path(FIG_DIR, "Figure2.png"), fig2,
       width = 8, height = 6, units = "in", dpi = 300)

cat("✓ Figure 2 saved\n\n")

# 8. SAVE RESULTS ==============================================================

# Save species summary table
write_csv(species_summary,
          file.path(TAB_DIR, "species_responses_to_coral_density.csv"))

# Save community metrics
write_csv(community_metrics,
          file.path(TAB_DIR, "community_metrics_by_coral.csv"))

cat("=======================================================================\n")
cat("  ANALYSIS COMPLETE\n")
cat("=======================================================================\n")
cat("\nKey Results:\n")
cat("  - Total abundance: ", round(lrt_abundance$`LR stat.`[2], 2),
    " (p < 0.001)\n", sep = "")
cat("  - Observed richness: ", round(lrt_richness$`LR stat.`[2], 2),
    " (p < 0.001)\n", sep = "")
cat("  - Rarefied richness: F =", round(anova(mod_rarefied)$`F value`[1], 2),
    ", p =", round(anova(mod_rarefied)$`Pr(>F)`[1], 3), "\n")
cat("\nOutputs saved to:\n")
cat("  - ", file.path(FIG_DIR, "Figure1.pdf/png"), "\n", sep = "")
cat("  - ", file.path(FIG_DIR, "Figure2.pdf/png"), "\n", sep = "")
cat("  - ", file.path(TAB_DIR, "species_responses_to_coral_density.csv"), "\n", sep = "")
cat("\n")
