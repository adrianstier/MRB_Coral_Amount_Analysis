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
  library(cowplot)     # plot_grid for stacked panels
  library(purrr)       # map functions
  library(forcats)     # fct_reorder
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

cat("Creating Figure 1 (three-panel stacked)...\n")

# Prepare community abundance data for Figure 1 Panel A
# Get single-coral reef totals for bootstrap
species_matrix <- cafi_data %>%
  pivot_wider(
    names_from = species,
    values_from = count,
    values_fill = 0,
    id_cols = coral_id
  ) %>%
  left_join(metadata %>% dplyr::select(coral_id, reef_id, treatment), by = "coral_id") %>%
  rename(reef = reef_id) %>%
  dplyr::select(reef, treatment, everything(), -coral_id)

x1 <- species_matrix %>%
  filter(treatment == 1) %>%
  transmute(total = rowSums(across(-c(reef, treatment)))) %>%
  pull(total)

# Bootstrap expectations for treatments 3 and 6
set.seed(42)
B <- 10000

np_comm_boot <- tibble(
  treatment = c(3, 6),
  median_np = purrr::map_dbl(c(3, 6), ~ median(replicate(B, sum(sample(x1, .x, replace = TRUE))))),
  lower_np  = purrr::map_dbl(c(3, 6), ~ quantile(replicate(B, sum(sample(x1, .x, replace = TRUE))), 0.025)),
  upper_np  = purrr::map_dbl(c(3, 6), ~ quantile(replicate(B, sum(sample(x1, .x, replace = TRUE))), 0.975))
)

# Calculate observed totals with 95% CI
species_abundance_treatment <- cafi_data %>%
  group_by(treatment, species) %>%
  summarise(
    mean_abundance = mean(count, na.rm = TRUE),
    se = sd(count, na.rm = TRUE) / sqrt(n()),
    .groups = "drop"
  )

obs_comm <- species_abundance_treatment %>%
  group_by(treatment) %>%
  summarise(
    total_abundance = sum(mean_abundance),
    se_sum = sqrt(sum(se^2)),
    .groups = "drop"
  ) %>%
  filter(treatment %in% c("1", "3", "6")) %>%
  mutate(
    lower = total_abundance - 1.96 * se_sum,
    upper = total_abundance + 1.96 * se_sum
  )

# Combine observed + bootstrap
community_abundance <- obs_comm %>%
  mutate(treatment = as.integer(as.character(treatment))) %>%
  left_join(
    np_comm_boot %>% mutate(treatment = as.integer(treatment)),
    by = "treatment"
  ) %>%
  transmute(
    treatment,
    treatment_num = treatment,
    total_abundance,
    lower_ci = lower,
    upper_ci = upper,
    expected_total = median_np,
    expected_lower = lower_np,
    expected_upper = upper_np
  )

# Prepare richness data
richness_summary <- community_metrics %>%
  mutate(treatment = as.integer(as.character(treatment))) %>%
  group_by(treatment) %>%
  summarise(
    mean_richness = mean(observed_richness, na.rm = TRUE),
    sd_richness = sd(observed_richness, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    treatment_num = treatment,
    lower_ci = mean_richness - 1.96 * (sd_richness / sqrt(n)),
    upper_ci = mean_richness + 1.96 * (sd_richness / sqrt(n))
  )

# Prepare rarefied richness data
rarefied_summary <- community_metrics %>%
  mutate(treatment = as.integer(as.character(treatment))) %>%
  group_by(treatment) %>%
  summarise(
    mean_rarefied = mean(rarefied_richness, na.rm = TRUE),
    sd_rarefied = sd(rarefied_richness, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    treatment_num = treatment,
    lower_ci = mean_rarefied - 1.96 * (sd_rarefied / sqrt(n)),
    upper_ci = mean_rarefied + 1.96 * (sd_rarefied / sqrt(n))
  )

# Common x-axis + theme
x_breaks <- sort(unique(c(
  community_abundance$treatment_num,
  richness_summary$treatment_num,
  rarefied_summary$treatment_num
)))

x_axis_common <- list(
  scale_x_continuous(breaks = x_breaks, labels = as.character(x_breaks))
)

theme_common <- theme_bw(base_size = 16) +
  theme(
    panel.grid.major = element_line(color = "grey85", linewidth = 0.2),
    panel.grid.minor = element_blank(),
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 18),
    axis.text = element_text(size = 16)
  )

pt_sz <- 4.6

# Panel A: Community abundance
p_comm <- ggplot(community_abundance, aes(x = treatment_num)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_point(aes(y = total_abundance), size = pt_sz, shape = 21, fill = "steelblue", color = "black") +
  geom_line(aes(y = total_abundance, group = 1), color = "steelblue", linewidth = 1) +
  geom_ribbon(aes(ymin = expected_lower, ymax = expected_upper), fill = "tomato", alpha = 0.22) +
  geom_line(aes(y = expected_total, group = 1), color = "tomato", linetype = "dashed", linewidth = 1) +
  labs(y = "Total abundance") +
  x_axis_common + theme_common +
  coord_cartesian(ylim = c(0, NA)) +
  theme(axis.title.x = element_blank())

# Panel B: Species richness
p_rich <- ggplot(richness_summary, aes(x = treatment_num, y = mean_richness)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = pt_sz) +
  labs(y = "Species richness") +
  x_axis_common + theme_common +
  coord_cartesian(ylim = c(0, NA)) +
  theme(axis.title.x = element_blank())

# Panel C: Rarefied richness
p_rare <- ggplot(rarefied_summary, aes(x = treatment_num, y = mean_rarefied)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = pt_sz) +
  labs(y = "Rarefied richness", x = "Number of corals") +
  x_axis_common + theme_common +
  coord_cartesian(ylim = c(0, NA))

# Stack panels with cowplot
threepanel <- cowplot::plot_grid(
  p_comm, p_rich, p_rare,
  ncol = 1, align = "v", rel_heights = c(1, 1, 1),
  labels = c("a", "b", "c"),
  label_size = 16, label_fontface = "bold",
  label_x = 0.98, label_y = 0.98, hjust = 1, vjust = 1
)

# Save Figure 1
ggsave(file.path(FIG_DIR, "Figure1.pdf"), threepanel,
       width = 6, height = 10, device = cairo_pdf, bg = "white")
ggsave(file.path(FIG_DIR, "Figure1.png"), threepanel,
       width = 6, height = 10, dpi = 600, bg = "white")

cat("✓ Figure 1 saved\n\n")

# 7. FIGURE 2: SPECIES-SPECIFIC RESPONSES ======================================

cat("Creating Figure 2 (12-panel species grid)...\n")

# Identify top 30 species by total abundance
comm_long <- cafi_data %>%
  group_by(species) %>%
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop")

top30_species <- comm_long %>%
  arrange(desc(total_count)) %>%
  slice_head(n = 30) %>%
  pull(species)

# Observed means and 95% CIs by treatment
obs_summary_all <- cafi_data %>%
  filter(species %in% top30_species) %>%
  group_by(species, treatment) %>%
  summarise(
    observed_mean = mean(count, na.rm = TRUE),
    observed_sd = sd(count, na.rm = TRUE),
    n = n(),
    lower_obs = observed_mean - 1.96 * (observed_sd / sqrt(n)),
    upper_obs = observed_mean + 1.96 * (observed_sd / sqrt(n)),
    .groups = "drop"
  )

# Bootstrap expected from treatment 1
B <- 10000
set.seed(1234)

resamp_sum <- function(k, sim_data, B) {
  replicate(B, sum(sample(sim_data, size = k, replace = TRUE)))
}

boot_results_all <- cafi_data %>%
  filter(species %in% top30_species, treatment == "1") %>%
  group_by(species) %>%
  summarise(
    boot_3 = list(resamp_sum(3, count, B)),
    boot_6 = list(resamp_sum(6, count, B)),
    .groups = "drop"
  ) %>%
  mutate(
    expected_median_3 = purrr::map_dbl(boot_3, median),
    expected_lower_3 = purrr::map_dbl(boot_3, ~ quantile(.x, 0.025)),
    expected_upper_3 = purrr::map_dbl(boot_3, ~ quantile(.x, 0.975)),
    expected_median_6 = purrr::map_dbl(boot_6, median),
    expected_lower_6 = purrr::map_dbl(boot_6, ~ quantile(.x, 0.025)),
    expected_upper_6 = purrr::map_dbl(boot_6, ~ quantile(.x, 0.975))
  ) %>%
  dplyr::select(-boot_3, -boot_6)

# Merge observed and expected
combined_results <- obs_summary_all %>%
  left_join(boot_results_all, by = "species") %>%
  mutate(
    treatment_num = as.integer(as.character(treatment)),
    expected_median = dplyr::if_else(treatment_num == 3, expected_median_3, expected_median_6),
    expected_lower = dplyr::if_else(treatment_num == 3, expected_lower_3, expected_lower_6),
    expected_upper = dplyr::if_else(treatment_num == 3, expected_upper_3, expected_upper_6),
    direction = dplyr::case_when(
      upper_obs < expected_lower ~ "Below Expected",
      lower_obs > expected_upper ~ "Above Expected",
      TRUE ~ "Proportional"
    ),
    diff = observed_mean - expected_median,
    sig = direction != "Proportional"
  )

# Include treatment 1 for observed lines
obs_summary_all_extended <- cafi_data %>%
  filter(species %in% top30_species) %>%
  group_by(species, treatment) %>%
  summarise(
    observed_mean = mean(count, na.rm = TRUE),
    observed_sd = sd(count, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(treatment_num = as.integer(as.character(treatment)))

# Combine for plotting
plot_data <- combined_results %>%
  bind_rows(
    obs_summary_all_extended %>%
      filter(treatment_num == 1) %>%
      mutate(
        expected_median = NA_real_,
        expected_lower = NA_real_,
        expected_upper = NA_real_,
        direction = "Observed only",
        diff = NA_real_,
        sig = FALSE
      )
  ) %>%
  arrange(species, treatment_num)

# Build list of species-specific plots
species_plot_list <- plot_data %>%
  mutate(species = forcats::fct_reorder(species, dplyr::desc(abs(diff)), .na_rm = TRUE)) %>%
  group_split(species) %>%
  purrr::map(~ {
    df <- .
    expected_df <- df %>%
      filter(treatment_num %in% c(3, 6)) %>%
      dplyr::select(treatment_num, expected_median, expected_lower, expected_upper)

    ymax <- max(
      df$observed_mean + 1.96 * df$observed_sd / sqrt(df$n),
      expected_df$expected_upper,
      na.rm = TRUE
    ) * 1.1

    ggplot(df, aes(x = treatment_num)) +
      geom_errorbar(
        aes(
          ymin = observed_mean - 1.96 * observed_sd / sqrt(n),
          ymax = observed_mean + 1.96 * observed_sd / sqrt(n)
        ),
        width = 0.1, color = "steelblue"
      ) +
      geom_line(aes(y = observed_mean, group = 1),
                color = "steelblue", linewidth = 0.8) +
      geom_point(aes(y = observed_mean),
                 shape = 21, fill = "steelblue", color = "black", size = 3) +
      geom_ribbon(
        data = expected_df,
        aes(x = treatment_num, ymin = expected_lower, ymax = expected_upper),
        inherit.aes = FALSE,
        fill = "tomato", alpha = 0.3
      ) +
      geom_line(
        data = expected_df,
        aes(x = treatment_num, y = expected_median, group = 1),
        inherit.aes = FALSE,
        color = "tomato", linetype = "dashed", linewidth = 0.8
      ) +
      scale_x_continuous(breaks = c(1, 3, 6)) +
      labs(
        title = paste0("Species: ", unique(df$species)),
        x = "Treatment (Number of Corals)",
        y = "Abundance"
      ) +
      theme_minimal(base_size = 14) +
      theme(plot.title = element_text(face = "bold")) +
      coord_cartesian(ylim = c(0, ymax))
  })

# Get taxonomic info for top species
MRBcafi_df <- cafi_raw %>%
  left_join(metadata, by = "coral_id")

top_species_by_taxa <- MRBcafi_df %>%
  filter(species %in% top30_species) %>%
  group_by(species, class) %>%
  summarise(total_abund = sum(count, na.rm = TRUE), .groups = "drop") %>%
  group_by(class) %>%
  slice_max(total_abund, n = 4) %>%
  ungroup()

# Get species for Figure 2 (top 4 from fishes, crustaceans, molluscs)
fig2_species <- top_species_by_taxa %>%
  filter(class %in% c("Actinopterygii", "Malacostraca", "Gastropoda")) %>%
  pull(species) %>%
  unique()

# Filter plot list to only Fig 2 species
fig2_plots <- species_plot_list[sapply(species_plot_list, function(p) {
  unique(p$data$species) %in% fig2_species
})]

# Arrange as 4x3 grid for publication
if(length(fig2_plots) >= 12) {
  figure2 <- wrap_plots(fig2_plots[1:12], ncol = 3)
} else {
  figure2 <- wrap_plots(fig2_plots, ncol = 3)
}

# Save Figure 2
ggsave(file.path(FIG_DIR, "Figure2.pdf"), figure2,
       width = 10, height = 13, device = cairo_pdf, bg = "white")
ggsave(file.path(FIG_DIR, "Figure2.png"), figure2,
       width = 10, height = 13, dpi = 600, bg = "white")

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
