#------------------------------------------------------------
# 1. Load Libraries and Data
#------------------------------------------------------------
# Load common libraries and additional packages
source("scripts/MRB/1.libraries.R")
library(tidyverse)
library(here)
library(ggplot2)

# Load CAFI Data: convert key columns to factors and remove rows with missing coral_id
MRBcafi_df <- read_csv(here("data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv")) %>%
  mutate(
    coral_id = as.factor(coral_id),
    site = as.factor(site)
  ) %>%
  filter(!is.na(coral_id))

# Load treatment information (includes reef positions)
treatment_df <- read_csv(here("data/MRB Amount/coral_id_position_treatment.csv")) %>%
  mutate(coral_id = as.factor(coral_id))

#------------------------------------------------------------
# 2. Process Treatment Data and Merge
#------------------------------------------------------------
# Extract row, column, and replicate information from the 'position' column,
# and create a unique reef identifier.
treatment_df <- treatment_df %>%
  mutate(
    row = str_extract(position, "^\\d+"),
    column = str_extract(position, "(?<=-)\\d+"),
    replicate = str_extract(position, "[A-Za-z]+")
  ) %>%
  mutate(across(c(row, column), as.integer)) %>%
  mutate(reef = paste0("Reef_", row, "-", column))

# Merge treatment info into the main dataset and check for missing treatments.
MRBcafi_df <- MRBcafi_df %>%
  left_join(treatment_df, by = "coral_id")
missing_treatment <- MRBcafi_df %>% filter(is.na(treatment)) %>% count()
print(missing_treatment)

#------------------------------------------------------------
# 3. Create Species-Level Data and Community Matrix
#------------------------------------------------------------
# Subset the data to fish (Actinopterygii) with species-level resolution.
fishes_df <- MRBcafi_df %>%
  filter(class == "Actinopterygii" & !is.na(species))

# Summarize fish abundance (total counts) per reef and species.
fish_abundance <- fishes_df %>%
  group_by(reef, species) %>%
  summarise(total_abundance = sum(count, na.rm = TRUE), .groups = "drop")

# Convert the data to a wide-format species matrix (one row per reef) and extract metadata.
fish_matrix <- fish_abundance %>%
  pivot_wider(names_from = species, values_from = total_abundance, values_fill = 0)

fish_metadata <- fish_matrix %>%
  dplyr::select(reef) %>%
  left_join(dplyr::select(MRBcafi_df, reef, treatment), by = "reef") %>%
  distinct()
# Remove the 'reef' column for community-level calculations.
fish_matrix2 <- fish_matrix %>% dplyr::select(-reef) %>% as.data.frame()
# Create alias for compatibility with downstream code
community_matrix <- fish_matrix2
rownames(community_matrix) <- fish_matrix$reef

#------------------------------------------------------------
# 4. Compute Community Metrics for Fishes and Plot
#------------------------------------------------------------
# Calculate diversity metrics:
# - Richness: number of species present.
# - Shannon and Simpson diversity indices.
# - Evenness (using Shannon divided by log(richness + 1) to avoid log(0)).
fish_richness <- rowSums(fish_matrix2 > 0)
fish_shannon <- diversity(fish_matrix2, index = "shannon")
fish_simpson <- diversity(fish_matrix2, index = "simpson")
fish_evenness <- fish_shannon / log(fish_richness + 1)

# Create a dataframe summarizing community metrics by reef.
fish_community_summary <- data.frame(
  reef = fish_matrix$reef,
  treatment = fish_metadata$treatment,
  richness = fish_richness,
  shannon_diversity = fish_shannon,
  simpson_diversity = fish_simpson,
  evenness = fish_evenness
)

# Reshape the data for plotting (one panel per metric).
fish_community_summary_long <- fish_community_summary %>%
  pivot_longer(cols = c(richness, shannon_diversity, evenness),
               names_to = "metric", values_to = "value")

# Plot fish community metrics across treatments.
p_fish_metrics <- ggplot(fish_community_summary_long, aes(x = as.factor(treatment), y = value, fill = as.factor(treatment))) +
  geom_boxplot(alpha = 0.7, outlier.shape = NA) +
  geom_jitter(width = 0.2, alpha = 0.6, size = 2, color = "black") +
  facet_wrap(~ metric, scales = "free_y", ncol = 1) +
  labs(
    title = "Community Metrics for Actinopterygii Across Treatments",
    x = "Treatment",
    y = "Value"
  ) +
  theme_bw(base_size = 16) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 14))
print(p_fish_metrics)

#------------------------------------------------------------
# 5. Multivariate Analyses for Fish Communities
#------------------------------------------------------------
# Calculate Gower distance for fish community data.
gower_dist_fish <- vegdist(fish_matrix2, method = "gower")
# Run PERMANOVA to test for treatment effects.
permanova_fish <- adonis2(gower_dist_fish ~ treatment, data = fish_metadata, permutations = 999)
print(permanova_fish)
# Run PERMDISP to test for homogeneity of dispersions.
betadisp_fish <- betadisper(gower_dist_fish, fish_metadata$treatment)
anova_betadisp_fish <- anova(betadisp_fish)
print(anova_betadisp_fish)

# Perform PCoA on fish community data.
pcoa_fish <- cmdscale(as.dist(gower_dist_fish), k = 2, eig = TRUE)
pcoa_scores_fish <- as.data.frame(pcoa_fish$points)
colnames(pcoa_scores_fish) <- c("PCoA1", "PCoA2")
pcoa_scores_fish$reef <- fish_matrix$reef
pcoa_scores_fish <- left_join(pcoa_scores_fish, fish_metadata, by = "reef")
# Compute species loadings onto the PCoA axes.
species_loadings_fish <- wascores(pcoa_fish$points, fish_matrix2)
species_loadings_fish_df <- as.data.frame(species_loadings_fish)
colnames(species_loadings_fish_df) <- c("PCoA1", "PCoA2")
species_loadings_fish_df$species <- rownames(species_loadings_fish)
species_loadings_fish_df <- species_loadings_fish_df %>%
  mutate(contribution = sqrt(PCoA1^2 + PCoA2^2)) %>%
  arrange(desc(contribution)) %>%
  slice(1:10)

# Compute convex hulls for each treatment group for the PCoA plot.
draw_hull <- function(data) data[chull(data$PCoA1, data$PCoA2), ]
hull_fish <- pcoa_scores_fish %>%
  group_by(treatment) %>%
  nest() %>%
  mutate(hull = map(data, draw_hull)) %>%
  unnest(hull)

# Plot the PCoA ordination with treatment hulls and species vectors.
p_pcoa <- ggplot(pcoa_scores_fish, aes(x = PCoA1, y = PCoA2, color = as.factor(treatment))) +
  geom_polygon(data = hull_fish, aes(x = PCoA1, y = PCoA2, fill = as.factor(treatment), group = treatment),
               alpha = 0.2, color = NA) +
  geom_point(size = 4, alpha = 0.8) +
  geom_segment(data = species_loadings_fish_df, aes(x = 0, y = 0, xend = PCoA1, yend = PCoA2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black", linewidth = 1) +
  geom_text(data = species_loadings_fish_df, aes(x = PCoA1, y = PCoA2, label = species),
            hjust = 1.1, vjust = 1.1, size = 4, color = "black") +
  labs(
    title = "PCoA Ordination of Fish Communities with Treatment Hulls",
    subtitle = "Top 10 Contributing Fish Species",
    x = "PCoA Axis 1",
    y = "PCoA Axis 2",
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 16) +
  theme(legend.position = "right",
        axis.text = element_text(size = 12),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5, size = 12))
print(p_pcoa)

# NMDS Ordination of fish communities (Binary Jaccard)
set.seed(42)
nmds_jaccard <- metaMDS(vegdist(fish_matrix2 > 0, method = "jaccard"), k = 2, trymax = 100)
nmds_scores <- as.data.frame(vegan::scores(nmds_jaccard, display = "sites"))
nmds_scores$treatment <- fish_metadata$treatment
envfit_jaccard <- envfit(nmds_jaccard, fish_matrix2, perm = 999)
species_vectors <- as.data.frame(envfit_jaccard$vectors$arrows * sqrt(envfit_jaccard$vectors$r))
species_vectors <- species_vectors %>%
  rownames_to_column(var = "species") %>%
  mutate(magnitude = sqrt(NMDS1^2 + NMDS2^2)) %>%
  arrange(desc(magnitude)) %>%
  slice(1:10)
p_nmds <- ggplot(nmds_scores, aes(x = NMDS1, y = NMDS2, color = as.factor(treatment))) +
  geom_polygon(data = nmds_scores %>% group_by(treatment) %>% slice(chull(NMDS1, NMDS2)),
               aes(x = NMDS1, y = NMDS2, fill = as.factor(treatment), group = treatment),
               alpha = 0.2, color = NA) +
  geom_point(size = 4, alpha = 0.7) +
  geom_segment(data = species_vectors, aes(x = 0, y = 0, xend = NMDS1, yend = NMDS2),
               arrow = arrow(length = unit(0.2, "cm")), color = "black", linewidth = 1) +
  geom_text(data = species_vectors, aes(x = NMDS1, y = NMDS2, label = species),
            hjust = 1, vjust = 1, size = 5, color = "black", fontface = "bold") +
  labs(
    title = "NMDS Ordination with Top 10 Species (Binary Jaccard)",
    x = "NMDS Axis 1",
    y = "NMDS Axis 2",
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw(base_size = 16) +
  theme(legend.position = "right", plot.title = element_text(face = "bold", hjust = 0.5))
print(p_nmds)

#------------------------------------------------------------
# 6. Fish Abundance by Treatment (Community-Level) with NB Bootstrapping
#------------------------------------------------------------
# Calculate replicate-level total fish abundance for the baseline (treatment 1)
fish_reps <- fish_matrix %>%
  left_join(fish_metadata, by = "reef") %>%
  filter(treatment == 1) %>%
  mutate(total_fish = rowSums(dplyr::select(., -c(reef, treatment)))) %>%
  dplyr::select(reef, total_fish)

# Compute baseline statistics (mean, variance) for treatment 1
baseline_fish_mean <- mean(fish_reps$total_fish)
baseline_fish_variance <- var(fish_reps$total_fish)
# NB dispersion parameter: size = mu^2 / (Var - mu)
size_fish <- baseline_fish_mean^2 / (baseline_fish_variance - baseline_fish_mean)

B <- 10000  # Number of bootstrap iterations

# Bootstrap baseline abundance using NB model
baseline_fish_boot <- rnbinom(B, size = size_fish, mu = baseline_fish_mean)
# Scale parameters for treatments 3 and 6 (additive model)
expected_fish_3_boot <- rnbinom(B, size = 3 * size_fish, mu = 3 * baseline_fish_mean)
expected_fish_6_boot <- rnbinom(B, size = 6 * size_fish, mu = 6 * baseline_fish_mean)

# Compute expected means and 95% CIs from bootstraps
expected_fish_3_mean <- mean(expected_fish_3_boot)
expected_fish_6_mean <- mean(expected_fish_6_boot)
expected_fish_3_ci <- quantile(expected_fish_3_boot, probs = c(0.025, 0.975))
expected_fish_6_ci <- quantile(expected_fish_6_boot, probs = c(0.025, 0.975))

# Compute observed mean fish abundance per treatment by merging fish_abundance with metadata
mean_fish_abundance <- fish_abundance %>%
  left_join(fish_metadata, by = "reef") %>%
  group_by(treatment) %>%
  summarise(
    mean_abundance = mean(total_abundance, na.rm = TRUE),
    se_abundance = ifelse(n() > 1, sd(total_abundance, na.rm = TRUE) / sqrt(n()), NA),
    .groups = "drop"
  )

# Incorporate NB-bootstrapped expected values (expected values for treatment 1 are NA)
mean_fish_abundance <- mean_fish_abundance %>%
  mutate(
    expected_mean = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ expected_fish_3_mean,
      treatment == 6 ~ expected_fish_6_mean,
      TRUE ~ NA_real_
    ),
    expected_lower = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ expected_fish_3_ci[1],
      treatment == 6 ~ expected_fish_6_ci[1],
      TRUE ~ NA_real_
    ),
    expected_upper = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ expected_fish_3_ci[2],
      treatment == 6 ~ expected_fish_6_ci[2],
      TRUE ~ NA_real_
    )
  )

# Plot observed vs. expected mean fish abundance.
# Note: geom_ribbon() is added with group = 1 so that a ribbon is drawn across the discrete x values.
p_fish_abundance <- ggplot(mean_fish_abundance, aes(x = as.factor(treatment))) +
  # Observed mean abundance: error bars and points (steelblue)
  geom_errorbar(aes(ymin = mean_abundance - se_abundance, ymax = mean_abundance + se_abundance),
                width = 0.2, color = "steelblue") +
  geom_point(aes(y = mean_abundance), size = 3, color = "steelblue") +
  # Expected abundance: ribbon for 95% CI, dashed line and points (tomato) for treatments 3 and 6
  geom_ribbon(aes(ymin = expected_lower, ymax = expected_upper, group = 1),
              fill = "tomato", alpha = 0.2) +
  geom_line(aes(y = expected_mean, group = 1), linetype = "dashed", color = "tomato") +
  geom_point(aes(y = expected_mean), shape = 17, size = 3, color = "tomato") +
  labs(
    title = "Observed vs. Expected Mean Fish Abundance Across Treatments",
    subtitle = "Expected values (ribbon and dashed line) shown for treatments 3 and 6 only (NB bootstrapped)",
    x = "Treatment (Number of Corals)",
    y = "Mean Abundance ± SE"
  ) +
  theme_bw(base_size = 16) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5)
  )
print(p_fish_abundance)



#------------------------------------------------------------
# 7. Fish Abundance by Treatment by Species Using t-Based Approach
#------------------------------------------------------------

# (1) Compute species-level mean fish abundance per treatment with SE.
species_abundance_treatment <- fish_abundance %>%
  left_join(fish_metadata, by = "reef") %>%
  group_by(treatment, species) %>%
  summarise(
    mean_abundance = mean(total_abundance, na.rm = TRUE),
    se_abundance   = sd(total_abundance, na.rm = TRUE) / sqrt(n()),
    n              = n(),
    .groups        = "drop"
  ) %>%
  # Ensure each species has rows for treatments 1, 3, and 6.
  complete(species, treatment = c(1, 3, 6))

# (2) Extract baseline (treatment 1) values for each species.
species_baseline <- species_abundance_treatment %>%
  filter(treatment == 1) %>%
  dplyr::select(species, mean_abundance, se_abundance, n) %>%
  rename(
    baseline_abundance = mean_abundance,
    baseline_se        = se_abundance,
    baseline_n         = n
  )

# (3) Merge baseline values and compute expected values using a t-based approach.
# For treatment 1, expected values are NA.
# For treatment 3 and 6, we assume:
#    expected mean = k * baseline_abundance,
#    expected SE   = sqrt(k) * baseline_se,
# and use a z-value of 1.96 for the 95% CI.
species_abundance_treatment <- species_abundance_treatment %>%
  left_join(species_baseline, by = "species") %>%
  rowwise() %>%
  mutate(
    expected_abundance = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ 3 * baseline_abundance,
      treatment == 6 ~ 6 * baseline_abundance,
      TRUE ~ NA_real_
    ),
    expected_se = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ sqrt(3) * baseline_se,
      treatment == 6 ~ sqrt(6) * baseline_se,
      TRUE ~ NA_real_
    ),
    expected_lower = if_else(!is.na(expected_abundance),
                             expected_abundance - 1.96 * expected_se,
                             NA_real_),
    expected_upper = if_else(!is.na(expected_abundance),
                             expected_abundance + 1.96 * expected_se,
                             NA_real_),
    lower_ci = if_else(!is.na(mean_abundance),
                       mean_abundance - 1.96 * se_abundance,
                       NA_real_),
    upper_ci = if_else(!is.na(mean_abundance),
                       mean_abundance + 1.96 * se_abundance,
                       NA_real_)
  ) %>%
  ungroup() %>%
  mutate(treatment_num = as.numeric(as.character(treatment)))

# (4) Subset for the top 20 species.
species_top20 <- species_abundance_treatment %>%
  group_by(species) %>%
  summarise(total = sum(mean_abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total)) %>%
  slice_head(n = 20)

species_top20_data <- species_abundance_treatment %>%
  filter(species %in% species_top20$species)

# (5) Plot observed vs. expected abundance for the top 20 species.
p_fish_species <- ggplot(species_top20_data, aes(x = as.factor(treatment), y = mean_abundance, group = species)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_point(size = 3, shape = 21, fill = "steelblue", color = "black") +
  geom_line(color = "steelblue", size = 1) +
  geom_ribbon(aes(ymin = expected_lower, ymax = expected_upper, group = species),
              fill = "tomato", alpha = 0.2) +
  geom_line(aes(y = expected_abundance, group = species),
            linetype = "dashed", size = 1, color = "tomato") +
  facet_wrap(~ species, scales = "free_y", ncol = 4) +
  labs(
    title = "Observed vs. Expected Abundance of Top 20 Fish Species",
    subtitle = "Expected values computed using baseline (t-based scaling) for treatments 3 and 6",
    x = "Treatment (Number of Corals)",
    y = "Mean Abundance ± SE"
  ) +
  theme_bw(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", hjust = 0.5, size = 8),
    plot.subtitle = element_text(hjust = 0.5, size = 10)
  )
print(p_fish_species)

# (6) From the top 20 data, subset the four most abundant species.
top_4_species <- species_top20 %>%
  arrange(desc(total)) %>%
  slice_head(n = 4) %>%
  pull(species)

species_top4_data <- species_top20_data %>%
  filter(species %in% top_4_species)

# (7) Plot observed vs. expected abundance for the top 4 species.
p_top4_species <- ggplot(species_top4_data, aes(x = as.factor(treatment), y = mean_abundance, group = species)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_point(size = 3, shape = 21, fill = "steelblue", color = "black") +
  geom_line(color = "steelblue", size = 1) +
  geom_ribbon(aes(ymin = expected_lower, ymax = expected_upper, group = species),
              fill = "tomato", alpha = 0.2) +
  geom_line(aes(y = expected_abundance, group = species),
            linetype = "dashed", size = 1, color = "tomato") +
  facet_wrap(~ species, scales = "free_y", ncol = 2) +
  labs(
    title = "Observed vs. Expected Abundance of Top 4 Fish Species",
    subtitle = "Expected values computed using baseline (t-based scaling) for treatments 3 and 6",
    x = "Treatment (Number of Corals)",
    y = "Mean Abundance ± SE"
  ) +
  theme_bw(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(face = "bold", size = 10),
    axis.text.y = element_text(size = 10),
    strip.text = element_text(face = "bold", size = 12),
    plot.title = element_text(face = "bold", hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, size = 12)
  )
print(p_top4_species)


#------------------------------------------------------------
# 8. Scaling Plots for Species Richness and Rarefied Richness
#------------------------------------------------------------
# Compute species richness and rarefied richness from the community matrix.
species_richness <- rowSums(community_matrix > 0)
min_sample_size <- min(rowSums(community_matrix))
rarefied_richness <- rarefy(community_matrix, sample = min_sample_size)
community_summary <- data.frame(
  reef = rownames(community_matrix),
  richness = species_richness,
  rarefied_richness = rarefied_richness
)
if (any(grepl("Reef_", fish_metadata$reef))) {
  community_summary$reef <- fish_metadata$reef
}
community_summary <- left_join(community_summary, fish_metadata, by = "reef")

# Summarize species richness per treatment.
richness_summary <- community_summary %>%
  group_by(treatment) %>%
  summarise(
    mean_richness = mean(richness, na.rm = TRUE),
    sd_richness = sd(richness, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    se = sd_richness / sqrt(n),
    lower_ci = mean_richness - 1.96 * se,
    upper_ci = mean_richness + 1.96 * se,
    treatment_num = as.numeric(as.character(treatment))
  )
# For richness, expected values are computed only for treatments 3 and 6.
baseline_mean <- richness_summary %>% filter(treatment == 1) %>% pull(mean_richness) %>% .[1]
baseline_se <- richness_summary %>% filter(treatment == 1) %>% pull(se) %>% .[1]
richness_summary <- richness_summary %>%
  mutate(
    expected_richness = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean * 3,
      treatment == 6 ~ baseline_mean * 6,
      TRUE ~ NA_real_
    ),
    expected_lower = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean * 3 - 1.96 * (baseline_se * 3),
      treatment == 6 ~ baseline_mean * 6 - 1.96 * (baseline_se * 6),
      TRUE ~ NA_real_
    ),
    expected_upper = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean * 3 + 1.96 * (baseline_se * 3),
      treatment == 6 ~ baseline_mean * 6 + 1.96 * (baseline_se * 6),
      TRUE ~ NA_real_
    )
  )

# Plot observed vs. expected species richness.
p_species_richness <- ggplot(richness_summary, aes(x = treatment_num)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_point(aes(y = mean_richness), size = 3, shape = 21, fill = "steelblue", color = "black") +
  geom_line(aes(y = mean_richness, group = 1), color = "steelblue", size = 1) +
  geom_ribbon(aes(ymin = expected_lower, ymax = expected_upper), fill = "tomato", alpha = 0.2) +
  geom_line(aes(y = expected_richness, group = 1), color = "tomato", linetype = "dashed", size = 1) +
  scale_x_continuous(breaks = richness_summary$treatment_num, labels = richness_summary$treatment) +
  labs(
    title = "Observed vs. Expected Species Richness",
    subtitle = "Observed values in steelblue; Expected values (scaled from treatment 1) in tomato",
    x = "Treatment (Number of Corals)",
    y = "Species Richness"
  ) +
  theme_bw(base_size = 16) +
  theme(panel.grid.major = element_line(color = "grey85", size = 0.2),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))
print(p_species_richness)

# Summarize rarefied richness per treatment.
rarefied_summary <- community_summary %>%
  group_by(treatment) %>%
  summarise(
    mean_rarefied = mean(rarefied_richness, na.rm = TRUE),
    sd_rarefied = sd(rarefied_richness, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  ) %>%
  mutate(
    se = sd_rarefied / sqrt(n),
    lower_ci = mean_rarefied - 1.96 * se,
    upper_ci = mean_rarefied + 1.96 * se,
    treatment_num = as.numeric(as.character(treatment))
  )
# For rarefied richness, expected values apply only to treatments 3 and 6.
baseline_mean_r <- rarefied_summary %>% filter(treatment == 1) %>% pull(mean_rarefied) %>% .[1]
baseline_se_r <- rarefied_summary %>% filter(treatment == 1) %>% pull(se) %>% .[1]
rarefied_summary <- rarefied_summary %>%
  mutate(
    expected_rarefied = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean_r * 3,
      treatment == 6 ~ baseline_mean_r * 6,
      TRUE ~ NA_real_
    ),
    expected_lower = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean_r * 3 - 1.96 * (baseline_se_r * 3),
      treatment == 6 ~ baseline_mean_r * 6 - 1.96 * (baseline_se_r * 6),
      TRUE ~ NA_real_
    ),
    expected_upper = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean_r * 3 + 1.96 * (baseline_se_r * 3),
      treatment == 6 ~ baseline_mean_r * 6 + 1.96 * (baseline_se_r * 6),
      TRUE ~ NA_real_
    )
  )

# Plot observed vs. expected rarefied species richness.
p_rarefied_richness <- ggplot(rarefied_summary, aes(x = treatment_num)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_point(aes(y = mean_rarefied), size = 3, shape = 21, fill = "steelblue", color = "black") +
  geom_line(aes(y = mean_rarefied, group = 1), color = "steelblue", size = 1) +
  geom_ribbon(aes(ymin = expected_lower, ymax = expected_upper), fill = "tomato", alpha = 0.2) +
  geom_line(aes(y = expected_rarefied, group = 1), color = "tomato", linetype = "dashed", size = 1) +
  scale_x_continuous(breaks = rarefied_summary$treatment_num, labels = rarefied_summary$treatment) +
  labs(
    title = "Observed vs. Expected Rarefied Species Richness",
    subtitle = "Observed values in steelblue; Expected values (scaled from treatment 1) in tomato",
    x = "Treatment (Number of Corals)",
    y = "Rarefied Species Richness"
  ) +
  theme_bw(base_size = 16) +
  theme(panel.grid.major = element_line(color = "grey85", size = 0.2),
        panel.grid.minor = element_blank(),
        plot.title = element_text(face = "bold", hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5))
print(p_rarefied_richness)

#------------------------------------------------------------
# 9. Save and Print Key Plots
#------------------------------------------------------------
# Save individual plots with descriptive filenames.
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fishes/fish_community_abundance_plot.png",
       plot = p_fish_abundance, width = 7, height = 5, dpi = 300,bg = "white")
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fishes/fish_top20_species_plot.png",
       plot = p_fish_species, width = 10, height = 8, dpi = 300)
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fishes/fish_species_richness_plot.png",
       plot = p_species_richness, width = 7, height = 5, dpi = 300,bg = "white")
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fish_rarefied_richness_plot.png",
       plot = p_rarefied_richness, width = 7, height = 5, dpi = 300,bg = "white")
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fishes/fish_pcoa_plot.png",
       plot = p_pcoa, width = 7, height = 5, dpi = 300,bg = "white")
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fishes/fish_nmds_plot.png",
       plot = p_nmds, width = 7, height = 5, dpi = 300,bg = "white")

# Combine selected plots into a composite figure and save it.
combined_plot <- wrap_plots(p_fish_abundance, p_species_richness, p_rarefied_richness, ncol = 1)
print(combined_plot)
ggsave("/Users/adrianstiermbp2023/CAFI_2025/output/figures_mrb/fishes/fish_three_panel_plot.png",
       plot = combined_plot, width = 7, height = 15, dpi = 300,bg = "white")


# ------------------------------------------------------------
# 10.0. Visualizing Relative Abundance of Top Fish Species by Treatment
# ------------------------------------------------------------

# Identify top 15 most abundant fish species
top_fish_species <- fishes_df %>%
  group_by(species) %>%
  summarise(total = sum(count, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total)) %>%
  slice(1:15) %>%
  pull(species)

# Summarize abundances and relative abundances by treatment
fish_abundance_summary <- fishes_df %>%
  filter(species %in% top_fish_species) %>%
  group_by(treatment, species) %>%
  summarise(abundance = sum(count, na.rm = TRUE), .groups = "drop") %>%
  group_by(treatment) %>%
  mutate(rel_abundance = abundance / sum(abundance)) %>%
  ungroup()

# Order species by total relative abundance
species_order <- fish_abundance_summary %>%
  group_by(species) %>%
  summarise(total = sum(rel_abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(species)

fish_abundance_summary$species <- factor(fish_abundance_summary$species, levels = rev(species_order))

# ----- A. Stacked Barplot -----

gg_fish_bar <- ggplot(fish_abundance_summary, aes(x = factor(treatment), y = rel_abundance, fill = species)) +
  geom_bar(stat = "identity", color = "black", width = 0.8) +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(
    title = "Relative Abundance of Top 15 Fish Species by Treatment",
    x = "Treatment (Number of Corals)",
    y = "Relative Abundance",
    fill = "Species"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 14),
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right"
  )

ggsave("output/figures_mrb/fishes/fish_rel_abundance_top_species_barplot.png", gg_fish_bar, width = 9, height = 6, dpi = 300, bg = "white")

# ----- B. Dot-Line Plot (Log Scale) -----

gg_fish_line <- ggplot(fish_abundance_summary, aes(x = factor(treatment), y = rel_abundance, group = species)) +
  geom_line(aes(color = species), linewidth = 1, alpha = 0.8) +
  geom_point(aes(color = species), size = 3) +
  scale_y_log10(labels = scales::label_percent(accuracy = 0.1)) +
  labs(
    title = "Relative Abundance of Top 15 Fish Species (log scale)",
    x = "Treatment (Number of Corals)",
    y = "Relative Abundance (log scale)",
    color = "Species"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "right",
    axis.text = element_text(size = 12),
    axis.title = element_text(size = 13),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

ggsave("output/figures_mrb/fishes/fish_rel_abundance_top_species_logline.png", gg_fish_line, width = 10, height = 6, dpi = 300, bg = "white")

# ----- C. Bubble Plot -----

gg_fish_bubble <- ggplot(fish_abundance_summary, aes(x = factor(treatment), y = species)) +
  geom_point(aes(size = rel_abundance, fill = rel_abundance), shape = 21, color = "black", alpha = 0.8) +
  scale_size(range = c(3, 12), name = "Relative Abundance") +
  scale_fill_viridis_c(name = "Relative Abundance", option = "D", direction = -1) +
  labs(
    title = "Bubble Plot: Top 15 Fish Species Relative Abundance by Treatment",
    x = "Treatment (Number of Corals)",
    y = "Species"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.y = element_text(face = "italic"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("output/figures_mrb/fish_rel_abundance_top_species_bubble.png", gg_fish_bubble, width = 10, height = 8, dpi = 300, bg = "white")
