

source("scripts/MRB/1.libraries.R")

# Load CAFI Data and filter out rows missing coral_id
MRBcafi_df <- read_csv(here("data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv")) %>%
  mutate(
    coral_id = as.factor(coral_id),
    site = as.factor(site)
  ) %>%
  filter(!is.na(coral_id))

MRBcafi_df <- MRBcafi_df %>% mutate(reef = paste(row, column, sep = "_"))

# =============================================================================
# Standalone R Script: Null Model Simulation for Species Co-occurrence 
#   (Incidence and Abundance Analyses at Global and Reef Scales with Bootstrap Resampling)
#
# Approach Overview:
# 1. Global Analysis (Coral-level):
#    - Build a community matrix from MRBcafi_df (each coral as a site).
#    - For incidence data: convert to binary; for abundance: retain raw counts.
#    - Compute the observed co-occurrence statistic using a checkerboard C-score metric.
#    - Generate a null distribution via permatfull() (fixed–fixed randomization).
#    - Compute standardized z-scores for each species pair and visualize via heatmaps & tables.
#
# 2. Stratified Analysis (Reef-level with Bootstrap Resampling):
#    - Aggregate data to the reef level by summing counts across corals.
#    - Use bootstrap resampling: repeatedly sample 3 reefs (with replacement) and pool their data.
#    - Compute observed and null co-occurrence statistics for each bootstrap replicate.
#    - Report the average observed and null expectations (with SES) via histograms and tables.
#
# =============================================================================

# ----------------------------
# Load Required Libraries
# ----------------------------
library(tidyverse)    # Data manipulation and plotting
library(vegan)        # Null model randomizations: permatfull()
library(gt)           # Publication-quality tables
library(ggplot2)      # Plotting
library(patchwork)    # Combine plots
library(reshape2)     # For reshaping matrices

# ----------------------------
# 0. Define Custom Functions
# ----------------------------
# Function for computing the mean checkerboard C-score on a binary matrix.
c.score <- function(binary_matrix) {
  n_species <- ncol(binary_matrix)
  pair_scores <- c()
  for (i in 1:(n_species - 1)) {
    for (j in (i + 1):n_species) {
      Ri <- sum(binary_matrix[, i])
      Rj <- sum(binary_matrix[, j])
      Sij <- sum(binary_matrix[, i] & binary_matrix[, j])
      pair_score <- (Ri - Sij) * (Rj - Sij)
      pair_scores <- c(pair_scores, pair_score)
    }
  }
  return(mean(pair_scores))
}

# Wrapper for oecosimu() (Incidence)
my.c.score <- function(x, nestfun, ...) { 
  c.score(x)
}

# Function for abundance data: similar metric but applied to raw counts.
abundance.score <- function(abundance_matrix) {
  n_species <- ncol(abundance_matrix)
  pair_scores <- c()
  for (i in 1:(n_species - 1)) {
    for (j in (i + 1):n_species) {
      Ri <- sum(abundance_matrix[, i])
      Rj <- sum(abundance_matrix[, j])
      Sij <- sum(apply(abundance_matrix[, c(i, j)], 1, min))
      pair_score <- (Ri - Sij) * (Rj - Sij)
      pair_scores <- c(pair_scores, pair_score)
    }
  }
  return(mean(pair_scores))
}

# Wrapper for oecosimu() (Abundance)
my.ab.score <- function(x, nestfun, ...) {
  abundance.score(x)
}

# Function to compute covariance matrix from binary data (if needed).
compute_covariance <- function(binary_matrix) {
  cov(binary_matrix)
}

# ----------------------------
# PART I: GLOBAL ANALYSIS (Coral-level)
# ----------------------------
cat("\n=== GLOBAL ANALYSIS: Building Global Community Matrix ===\n")
# Build community matrix: each row = coral_id; columns = species.
comm_matrix_df <- MRBcafi_df %>%
  filter(!is.na(species)) %>%
  group_by(coral_id, species) %>%
  summarise(count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = species, values_from = count, values_fill = list(count = 0))

cat("\nGlobal Community Matrix (first 6 rows):\n")
print(head(comm_matrix_df))
str(comm_matrix_df)

# Create Global Abundance and Incidence Matrices.
global_abundance_mat <- as.matrix(comm_matrix_df[,-1])
global_incidence_mat <- ifelse(global_abundance_mat > 0, 1, 0)

cat("\nDimensions of Global Abundance Matrix:", dim(global_abundance_mat), "\n")
cat("Dimensions of Global Incidence Matrix:", dim(global_incidence_mat), "\n")

# Compute observed global co-occurrence statistics.
obs_cscore_global_incidence <- c.score(global_incidence_mat)
obs_cscore_global_abundance <- abundance.score(global_abundance_mat)
cat("\nGlobal Observed C-score (Incidence):", obs_cscore_global_incidence, "\n")
cat("Global Observed C-score (Abundance):", obs_cscore_global_abundance, "\n")

# Run Global Null Model Simulations:
set.seed(123)
null_global_incidence <- oecosimu(global_incidence_mat, FUN = my.c.score, method = "swap", nsimul = 999, nestfun = mean)
set.seed(123)
null_global_abundance <- oecosimu(global_abundance_mat, FUN = my.ab.score, method = "quasiswap", nsimul = 999, nestfun = mean)

# Extract Global Statistics.
obs_global_inc <- as.numeric(as.character(null_global_incidence$statistic))
sim_global_inc <- as.numeric(as.character(null_global_incidence$oecosimu$simulated))
obs_global_ab <- as.numeric(as.character(null_global_abundance$statistic))
sim_global_ab <- as.numeric(as.character(null_global_abundance$oecosimu$simulated))

cat("\nGlobal Incidence - Observed:", obs_global_inc, "Range of Simulated:", range(sim_global_inc, na.rm = TRUE), "\n")
cat("Global Abundance - Observed:", obs_global_ab, "Range of Simulated:", range(sim_global_ab, na.rm = TRUE), "\n")

# Plot Global Null Distributions.
global_inc_df <- tibble(sim = sim_global_inc)
global_ab_df <- tibble(sim = sim_global_ab)

global_hist_inc <- ggplot(global_inc_df, aes(x = sim)) +
  geom_histogram(binwidth = diff(range(sim_global_inc, na.rm = TRUE))/30,
                 fill = "#3182bd", color = "white", alpha = 0.8) +
  geom_vline(xintercept = obs_global_inc, color = "red", linetype = "dashed", size = 1.2) +
  labs(title = "Global Null Model Simulation (Incidence Data)",
       subtitle = paste("Observed =", round(obs_global_inc, 2),
                        "\nSES =", round(null_global_incidence$oecosimu$z, 2),
                        "\np-value =", round(null_global_incidence$oecosimu$pval, 3)),
       x = "Simulated C-score", y = "Frequency") +
  theme_minimal(base_size = 14)

global_hist_ab <- ggplot(global_ab_df, aes(x = sim)) +
  geom_histogram(binwidth = diff(range(sim_global_ab, na.rm = TRUE))/30,
                 fill = "#2ca25f", color = "white", alpha = 0.8) +
  geom_vline(xintercept = obs_global_ab, color = "red", linetype = "dashed", size = 1.2) +
  labs(title = "Global Null Model Simulation (Abundance Data)",
       subtitle = paste("Observed =", round(obs_global_ab, 2),
                        "\nSES =", round(null_global_abundance$oecosimu$z, 2),
                        "\np-value =", round(null_global_abundance$oecosimu$pval, 3)),
       x = "Simulated C-score", y = "Frequency") +
  theme_minimal(base_size = 14)

global_hist_combined <- global_hist_inc + global_hist_ab
print(global_hist_combined)

# Global Results Tables.
global_results_inc <- tibble(
  Observed_Cscore = obs_global_inc,
  Mean_Null = mean(sim_global_inc, na.rm = TRUE),
  SD_Null = sd(sim_global_inc, na.rm = TRUE),
  SES = null_global_incidence$oecosimu$z,
  p_value = null_global_incidence$oecosimu$pval
)
gt_global_inc <- global_results_inc %>%
  gt() %>%
  tab_header(title = md("**Global Null Model Results (Incidence Data)**")) %>%
  fmt_number(columns = c(Observed_Cscore, Mean_Null, SD_Null, SES, p_value), decimals = 3) %>%
  cols_label(
    Observed_Cscore = "Observed C-score",
    Mean_Null = "Mean Null C-score",
    SD_Null = "SD of Null C-score",
    SES = "Standardized Effect Size",
    p_value = "p-value"
  )
print(gt_global_inc)

global_results_ab <- tibble(
  Observed_Cscore = obs_global_ab,
  Mean_Null = mean(sim_global_ab, na.rm = TRUE),
  SD_Null = sd(sim_global_ab, na.rm = TRUE),
  SES = null_global_abundance$oecosimu$z,
  p_value = null_global_abundance$oecosimu$pval
)
gt_global_ab <- global_results_ab %>%
  gt() %>%
  tab_header(title = md("**Global Null Model Results (Abundance Data)**")) %>%
  fmt_number(columns = c(Observed_Cscore, Mean_Null, SD_Null, SES, p_value), decimals = 3) %>%
  cols_label(
    Observed_Cscore = "Observed C-score",
    Mean_Null = "Mean Null C-score",
    SD_Null = "SD of Null C-score",
    SES = "Standardized Effect Size",
    p_value = "p-value"
  )
print(gt_global_ab)

# =============================================================================
# PART II: STRATIFIED ANALYSIS (Reef-Level Aggregation with Bootstrap Resampling)
# =============================================================================
cat("\n=== STRATIFIED ANALYSIS: Aggregating Data to Reef Level and Bootstrapping ===\n")
# Check that the 'reef' column exists; if not, provide a message.
if(!"reef" %in% colnames(MRBcafi_df)) {
  stop("Column 'reef' not found in MRBcafi_df. Please ensure MRBcafi_df contains a 'reef' column.")
}



# Aggregate data to reef level by summing counts for each species across all corals.
reef_comm_matrix_df <- MRBcafi_df %>%
  filter(!is.na(species)) %>%
  group_by(reef, species) %>%
  summarise(total_count = sum(count, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = species, values_from = total_count, values_fill = list(total_count = 0))
cat("\nPreview of Reef-level Community Matrix (first 6 rows):\n")
print(head(reef_comm_matrix_df))
str(reef_comm_matrix_df)

# Create Reef-level Abundance and Incidence Matrices.
reef_abundance_mat <- as.matrix(reef_comm_matrix_df[,-1])
reef_incidence_mat <- ifelse(reef_abundance_mat > 0, 1, 0)
cat("\nDimensions of Reef-level Abundance Matrix:", dim(reef_abundance_mat), "\n")
cat("Dimensions of Reef-level Binary Matrix:", dim(reef_incidence_mat), "\n")

# Compute observed reef-level co-occurrence statistics.
obs_cscore_reef_incidence <- c.score(reef_incidence_mat)
obs_cscore_reef_abundance <- abundance.score(reef_abundance_mat)
cat("\nObserved Reef-level C-score (Incidence):", obs_cscore_reef_incidence, "\n")
cat("Observed Reef-level C-score (Abundance):", obs_cscore_reef_abundance, "\n")

# Run null model simulation for reef-level data.
set.seed(123)
null_reef_incidence <- permatfull(reef_incidence_mat, fixedmar = "both", mtype = "prab", times = 999)
set.seed(123)
null_reef_abundance <- permatfull(reef_abundance_mat, fixedmar = "both", mtype = "count", times = 999)

# Compute covariance (or in our case, the C-score) for each simulated reef-level matrix.
reef_cov_list_inc <- lapply(null_reef_incidence$perm, compute_covariance)
reef_cov_array_inc <- simplify2array(reef_cov_list_inc)
null_mean_cov_reef_inc <- apply(reef_cov_array_inc, c(1, 2), mean)
null_sd_cov_reef_inc <- apply(reef_cov_array_inc, c(1, 2), sd)
z_scores_reef_inc <- (compute_covariance(reef_incidence_mat) - null_mean_cov_reef_inc) / null_sd_cov_reef_inc

reef_cov_list_ab <- lapply(null_reef_abundance$perm, compute_covariance)
reef_cov_array_ab <- simplify2array(reef_cov_list_ab)
null_mean_cov_reef_ab <- apply(reef_cov_array_ab, c(1, 2), mean)
null_sd_cov_reef_ab <- apply(reef_cov_array_ab, c(1, 2), sd)
z_scores_reef_ab <- (abundance.score(reef_abundance_mat) - null_mean_cov_reef_ab) / null_sd_cov_reef_ab

# Convert reef-level z-score matrices to long format.
z_long_reef_inc <- as.data.frame(as.table(z_scores_reef_inc))
colnames(z_long_reef_inc) <- c("Species1", "Species2", "Z_score")
z_long_reef_inc <- z_long_reef_inc %>% filter(Species1 != Species2)

z_long_reef_ab <- as.data.frame(as.table(z_scores_reef_ab))
colnames(z_long_reef_ab) <- c("Species1", "Species2", "Z_score")
z_long_reef_ab <- z_long_reef_ab %>% filter(Species1 != Species2)

# Create reef-level heatmaps.
reef_heatmap_inc <- ggplot(z_long_reef_inc, aes(x = Species1, y = Species2, fill = Z_score)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Z-score") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        panel.grid = element_blank()) +
  labs(title = "Reef-level Heatmap of Co-occurrence (Incidence Data)",
       subtitle = "Z = (Observed Cov - Mean Null Cov) / SD(Null Cov)",
       x = "Species", y = "Species")
reef_heatmap_inc_sig <- reef_heatmap_inc +
  geom_tile(data = z_long_reef_inc %>% filter(abs(Z_score) > 2),
            fill = NA, color = "black", size = 0.8)
print(reef_heatmap_inc_sig)

reef_heatmap_ab <- ggplot(z_long_reef_ab, aes(x = Species1, y = Species2, fill = Z_score)) +
  geom_tile(color = "white") +
  scale_fill_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0, name = "Z-score") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.text.y = element_text(size = 10),
        panel.grid = element_blank()) +
  labs(title = "Reef-level Heatmap of Co-occurrence (Abundance Data)",
       subtitle = "Z = (Observed Cov - Mean Null Cov) / SD(Null Cov)",
       x = "Species", y = "Species")
reef_heatmap_ab_sig <- reef_heatmap_ab +
  geom_tile(data = z_long_reef_ab %>% filter(abs(Z_score) > 2),
            fill = NA, color = "black", size = 0.8)
print(reef_heatmap_ab_sig)

# ------------------------------------------------------------
# PART III: BOOTSTRAP RESAMPLING AT THE REEF LEVEL
# ------------------------------------------------------------
cat("\n=== BOOTSTRAP RESAMPLING: Generating Null & Observed C-scores by Resampling 3 Reefs ===\n")
# Our goal: repeatedly sample (with replacement) 3 reefs, pool their data,
# and compute the co-occurrence statistic.
bootstrap_iterations <- 500
boot_results_incidence <- numeric(bootstrap_iterations)
boot_results_abundance <- numeric(bootstrap_iterations)
boot_null_means_inc <- numeric(bootstrap_iterations)
boot_null_means_ab <- numeric(bootstrap_iterations)

reef_ids <- unique(reef_comm_matrix_df$reef)
n_reefs <- length(reef_ids)
cat("\nReef IDs:\n")
print(reef_ids)

set.seed(123)
for(i in 1:bootstrap_iterations) {
  # Sample 3 reefs with replacement.
  sampled_reefs <- sample(reef_ids, size = 3, replace = TRUE)
  # Pool data from these reefs (summing counts across the reefs).
  pool_df <- reef_comm_matrix_df %>%
    filter(reef %in% sampled_reefs) %>%
    group_by(species) %>%
    summarise(Total = sum(total_count, na.rm = TRUE), .groups = "drop")
  # Create a one-row matrix representing pooled data.
  pool_mat_ab <- as.matrix(t(pool_df$Total))
  colnames(pool_mat_ab) <- pool_df$species
  pool_mat_inc <- ifelse(pool_mat_ab > 0, 1, 0)
  
  # Compute the observed co-occurrence statistic.
  boot_results_incidence[i] <- c.score(pool_mat_inc)
  boot_results_abundance[i] <- abundance.score(pool_mat_ab)
  
  # Run a null model simulation for the pooled incidence data.
  null_pool_inc <- permatfull(pool_mat_inc, fixedmar = "both", mtype = "prab", times = 99)
  boot_null_means_inc[i] <- mean(sapply(null_pool_inc$perm, c.score), na.rm = TRUE)
  
  # Run a null model simulation for the pooled abundance data.
  null_pool_ab <- permatfull(pool_mat_ab, fixedmar = "both", mtype = "count", times = 99)
  boot_null_means_ab[i] <- mean(sapply(null_pool_ab$perm, abundance.score), na.rm = TRUE)
}

# Compute averages over all bootstrap iterations.
avg_obs_inc <- mean(boot_results_incidence, na.rm = TRUE)
avg_null_inc <- mean(boot_null_means_inc, na.rm = TRUE)
ses_inc <- (avg_obs_inc - avg_null_inc) / sd(boot_results_incidence, na.rm = TRUE)

avg_obs_ab <- mean(boot_results_abundance, na.rm = TRUE)
avg_null_ab <- mean(boot_null_means_ab, na.rm = TRUE)
ses_ab <- (avg_obs_ab - avg_null_ab) / sd(boot_results_abundance, na.rm = TRUE)

cat("\nBootstrap (Incidence) - Avg Observed C-score =", round(avg_obs_inc, 2),
    ", Avg Null =", round(avg_null_inc, 2), ", SES =", round(ses_inc, 2), "\n")
cat("\nBootstrap (Abundance) - Avg Observed C-score =", round(avg_obs_ab, 2),
    ", Avg Null =", round(avg_null_ab, 2), ", SES =", round(ses_ab, 2), "\n")

# Plot bootstrap distributions.
boot_df_inc <- tibble(Cscore = boot_results_incidence)
boot_df_ab <- tibble(Cscore = boot_results_abundance)

boot_hist_inc <- ggplot(boot_df_inc, aes(x = Cscore)) +
  geom_histogram(binwidth = diff(range(boot_results_incidence, na.rm = TRUE))/30,
                 fill = "#3182bd", color = "white", alpha = 0.8) +
  geom_vline(xintercept = avg_obs_inc, color = "red", linetype = "dashed", size = 1.2) +
  labs(title = "Bootstrap Distribution (Incidence Data)",
       subtitle = paste("Avg Observed =", round(avg_obs_inc, 2),
                        "\nAvg Null =", round(avg_null_inc, 2)),
       x = "Pooled C-score", y = "Frequency") +
  theme_minimal(base_size = 14)

boot_hist_ab <- ggplot(boot_df_ab, aes(x = Cscore)) +
  geom_histogram(binwidth = diff(range(boot_results_abundance, na.rm = TRUE))/30,
                 fill = "#2ca25f", color = "white", alpha = 0.8) +
  geom_vline(xintercept = avg_obs_ab, color = "red", linetype = "dashed", size = 1.2) +
  labs(title = "Bootstrap Distribution (Abundance Data)",
       subtitle = paste("Avg Observed =", round(avg_obs_ab, 2),
                        "\nAvg Null =", round(avg_null_ab, 2)),
       x = "Pooled C-score", y = "Frequency") +
  theme_minimal(base_size = 14)

boot_hist_combined <- boot_hist_inc + boot_hist_ab
print(boot_hist_combined)

# Create a table summarizing the bootstrap resampling results.
boot_results <- tibble(
  Data_Type = c("Incidence", "Abundance"),
  Avg_Observed = c(avg_obs_inc, avg_obs_ab),
  Avg_Null = c(avg_null_inc, avg_null_ab),
  SES = c(ses_inc, ses_ab)
)
gt_boot <- boot_results %>%
  gt() %>%
  tab_header(
    title = md("**Bootstrap Resampling Results (3 Reefs Sampled with Replacement)**")
  ) %>%
  fmt_number(columns = c(Avg_Observed, Avg_Null, SES), decimals = 3) %>%
  cols_label(
    Data_Type = "Data Type",
    Avg_Observed = "Average Observed C-score",
    Avg_Null = "Average Null C-score",
    SES = "Standardized Effect Size (SES)"
  )
print(gt_boot)
# Optionally, save: gtsave(gt_boot, "output/Bootstrap_Resampling_Results.html")

cat("\n--- End of Script ---\n")