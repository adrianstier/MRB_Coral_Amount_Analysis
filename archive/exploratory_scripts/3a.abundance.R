# ==============================================================================
# File: 05_MRB_community_abundance_analysis.R
# Purpose: Build species/community matrices, quantify observed vs. expected totals,
#          richness metrics, and output publication-ready figures for MRB CAFI data.
# Inputs:  data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv
#          data/MRB Amount/coral_id_position_treatment.csv
# Outputs: output/figures_mrb/abundance/*.png  (plots)
#          output/objects_mrb/top_species_treatment_data.csv (tidy top-species data)
#          output/objects_mrb/mrb_comm_summaries.rds       (key R objects)
# Depends: R (>= 4.3), tidyverse, here, stringr, vegan, patchwork, cli
# Run after: 01_download_raw.R, 02_clean_merge.R (or ensure raw files are present)
# Author: Adrian C. Stier
# Date: 2025-07-22
# Repro notes: set.seed() used for all bootstrapping

# ==============================================================================
# 0. SETUP / HOUSEKEEPING
# ==============================================================================

## 0.1 Reproducibility settings ----------------------------------------------
set.seed(1234)                           # for any stochastic procedures
options(stringsAsFactors = FALSE, scipen = 999)  # avoid factors and sci. notation

## 0.2 Required packages ----------------------------------------------------
required_pkgs <- c(
  "here","dplyr","tidyr","readr","ggplot2","patchwork",
  "vegan","gt","tibble","stringr","lme4","broom.mixed","car",
  "purrr","lmerTest","cli","fitdistrplus",
  "performance","emmeans","MASS","broom","fs"
)

missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Please install missing packages: ", paste(missing_pkgs, collapse = ", "))
invisible(lapply(required_pkgs, library, character.only = TRUE))

## 0.3 Paths -------------------------------------------------------------
DATA_DIR   <- here("data", "MRB Amount")
FIG_DIR    <- here("output", "figures_mrb")
TAB_DIR    <- here("output", "tables_mrb")
OBJ_DIR    <- here("output", "objects_mrb")



# ---- 0.1 Parameters ------------------------------------------------------------
# Centralize tunable numbers so they are easy to change & document.
params <- list(
  bootstrap_B    = 10000,   # iterations for baseline bootstraps (community totals)
  sig_level      = 0.05,    # alpha for t-based CIs at species level
  top_n_species  = 20,      # how many species panels for the "top 20" plot
  target_orders  = c("Decapoda", "Perciformes", "Neogastropoda"), # focus orders
  fig_dpi        = 300,
  fig_bg         = "white",
  fig_comm_size   = c(8, 5.5),   # single community plots
  fig_top20_size  = c(10, 7.5),  # top-20 species panel
  fig_threepanel  = c(6, 10.5),  # three-panel stacked figure
  fig_orders_size = c(11, 8)     # order-level figures (landscape fit)
)
# ---- 0.2 Paths ----------------------------------------------------------------
# One place to edit where things live. No hard-coded absolute paths below.
paths <- list(
  data_dir       = here("data", "MRB Amount"),
  data_cafi      = here("data", "MRB Amount", "1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv"),
  data_treatment = here("data", "MRB Amount", "coral_id_position_treatment.csv"),
  out_root       = here("output", "figures_mrb"),
  out_dir_fig    = here("output", "figures_mrb", "abundance"),
  out_dir_data   = here("output", "objects_mrb"),
  out_dir_obj    = here("output", "objects_mrb"),
  out_dir_reports= here("output", "reports_mrb")  # PDFs/gt tables, etc.
)

# Ensure output directories exist
invisible(lapply(paths[c("out_root","out_dir_fig","out_dir_data","out_dir_obj","out_dir_reports")],
                 dir.create, recursive = TRUE, showWarnings = FALSE))

# ==== 1. Load Data --------------------------------------------------------------

cli::cli_h2("Loading data")

# Quick helpers
require_cols <- function(df, cols, name) {
  missing <- setdiff(cols, names(df))
  if (length(missing)) {
    stop(sprintf("[%s] missing required columns: %s", name, paste(missing, collapse = ", ")))
  }
}

# CAFI observations (counts per coral_id/species)
MRBcafi_df <- readr::read_csv(paths$data_cafi, show_col_types = FALSE, progress = FALSE)

# Ensure expected columns exist
require_cols(MRBcafi_df, c("coral_id", "species", "count"), "CAFI data")

MRBcafi_df <- MRBcafi_df %>%
  mutate(
    coral_id = as.factor(coral_id),
    site     = if ("site" %in% names(.)) as.factor(site) else NULL,
    count    = as.numeric(count)  # coerce in case CSV typed it oddly
  ) %>%
  filter(!is.na(coral_id))  # defensive: drop incomplete keys

# Treatment metadata (placement, treatment assignment)
treatment_df <- readr::read_csv(paths$data_treatment, show_col_types = FALSE, progress = FALSE)

require_cols(treatment_df, c("coral_id", "position", "treatment"), "Treatment data")




# ==== 2. Process Treatment Data & Merge ----------------------------------------

cli::cli_h2("Processing treatment metadata")
# Extract layout info (row/column/replicate) from position code and build reef label.
# Example position format assumed: "12-4A" -> row=12, column=4, replicate=A

treatment_df <- treatment_df %>%
  mutate(
    row       = str_extract(position, "^\\d+"),              # digits at start
    column    = str_extract(position, "(?<=-)\\d+"),          # digits after '-'
    replicate = str_extract(position, "[A-Za-z]+")             # trailing letters
  ) %>%
  mutate(across(c(row, column), as.integer)) %>%               # convert to ints
  mutate(reef = paste0("Reef_", row, "-", column))            # standardized reef ID

# Attach treatment info to observation rows
MRBcafi_df <- MRBcafi_df %>%
  left_join(treatment_df, by = "coral_id")

# Check if any rows lack treatment (useful to catch merging problems)
missing_treatment <- MRBcafi_df %>% filter(is.na(treatment)) %>% count()
cli::cli_alert_info("Rows missing treatment: {missing_treatment$n}")



# ==== 3. Species Matrices + Species×Treatment Summaries =======================

cli::cli_h2("Building species matrix & summarising species abundance")

# 3.0 Guardrails ---------------------------------------------------------------
MRBcafi_df <- MRBcafi_df %>%
  mutate(
    species = if ("species" %in% names(.)) trimws(species) else species,
    count   = as.numeric(count)
  )

# keep only identified species and non-missing counts
species_only_df <- MRBcafi_df %>%
  filter(!is.na(species) & species != "", !is.na(count)) %>%
  mutate(count = ifelse(count < 0, NA_real_, count))  # forbid negatives

neg_counts <- sum(is.na(species_only_df$count))
if (neg_counts > 0) {
  cli::cli_warn("{neg_counts} record(s) had negative counts; set to NA and dropped in sums.")
}

# 3.1 Aggregated long table: reef × species totals -----------------------------
species_abundance <- species_only_df %>%
  group_by(reef, species) %>%
  summarise(total_abundance = sum(count, na.rm = TRUE), .groups = "drop")

# 3.2 Wide species matrix (reef rows, species columns) -------------------------
species_matrix <- species_abundance %>%
  tidyr::pivot_wider(
    names_from  = species,
    values_from = total_abundance,
    values_fill = 0
  ) %>%
  relocate(reef) %>%
  distinct(reef, .keep_all = TRUE)

# 3.3 Metadata: one row per reef with treatment --------------------------------
metadata <- MRBcafi_df %>%
  distinct(reef, treatment) %>%
  right_join(species_matrix %>% 
  dplyr::select(reef), by = "reef") %>%
  mutate(
    reef      = factor(reef),
    treatment = factor(treatment, levels = c("1","3","6"))
  ) %>%
  arrange(reef)

stopifnot(nrow(metadata) == nrow(species_matrix))

# 3.4 Community matrix (numeric; rownames = reef) ------------------------------
community_matrix <- species_matrix %>%
  arrange(reef) %>%
  dplyr::select(-reef) %>%
  as.data.frame()
rownames(community_matrix) <- as.character(metadata$reef)

if (anyNA(community_matrix)) {
  cli::cli_warn("NAs found in community_matrix; converting to 0.")
  community_matrix[is.na(community_matrix)] <- 0
}

# 3.5 Diagnostics: zero-only rows/columns --------------------------------------
row_sums <- rowSums(community_matrix)
col_sums <- colSums(community_matrix)
n_zero_reefs   <- sum(row_sums == 0)
n_zero_species <- sum(col_sums == 0)
if (n_zero_reefs > 0)   cli::cli_warn("{n_zero_reefs} reef(s) have total abundance of 0.")
if (n_zero_species > 0) cli::cli_inform("{n_zero_species} species columns are all zeros.")

# 3.6 Species × Treatment summaries --------------------------------------------
# Long per-reef data aligned to metadata (for later bootstraps/plots)
species_long_by_reef <- species_matrix %>%
  arrange(reef) %>%
  tidyr::pivot_longer(-reef, names_to = "species", values_to = "abundance") %>%
  left_join(metadata, by = "reef")

# Treatment-level mean/SE per species
species_abundance_treatment <- species_long_by_reef %>%
  group_by(treatment, species) %>%
  summarise(
    mean_abundance = mean(abundance, na.rm = TRUE),
    sd_abundance   = sd(abundance,   na.rm = TRUE),
    n              = sum(!is.na(abundance)),
    .groups        = "drop"
  ) %>%
  mutate(se = sd_abundance / sqrt(n))

cli::cli_alert_success("Built species_matrix, community_matrix, metadata, and species_abundance_treatment.")






# ==== 4. Statistical tests: total community abundance =========================

cli::cli_h2("Model test: Treatment effect on total community abundance")

# Build reef-level totals (use community_matrix from Section 3)
totals_df <- tibble::tibble(
  reef       = rownames(community_matrix),
  total_abun = rowSums(community_matrix)
) %>%
  dplyr::left_join(metadata, by = "reef") %>%
  dplyr::filter(!is.na(treatment)) %>%
  dplyr::mutate(
    treatment     = factor(treatment, levels = c("1","3","6")),
    treatment_num = as.numeric(as.character(treatment))
  )

# 1) Fit Poisson first ---------------------------------------------------------
m_pois <- glm(total_abun ~ treatment, family = poisson, data = totals_df)

# 2) Check overdispersion; switch to NB if needed ------------------------------
disp_res <- performance::check_overdispersion(m_pois)
use_nb   <- isTRUE(disp_res$dispersion_ratio > 1.2 && disp_res$p < 0.05)

if (use_nb) {
  cli::cli_inform(sprintf(
    "Overdispersion detected (ratio = %.2f, p = %.3g); using negative-binomial GLM.",
    disp_res$dispersion_ratio, disp_res$p
  ))
  m_final   <- MASS::glm.nb(total_abun ~ treatment, data = totals_df)
  fam_label <- "negative binomial"
} else {
  cli::cli_inform("No meaningful overdispersion; keeping Poisson GLM.")
  m_final   <- m_pois
  fam_label <- "poisson"
}

# 3) Omnibus treatment effect (Type III) --------------------------------------
omni_tbl <- car::Anova(m_final, type = 3) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("term")

# 4) Coefficients (log-link); exponentiate for rate ratios ---------------------
coef_tbl <- broom::tidy(m_final, conf.int = TRUE) %>%
  dplyr::mutate(
    exp_est  = exp(estimate),
    exp_low  = exp(conf.low),
    exp_high = exp(conf.high)
  )

# 5) Marginal means & pairwise contrasts on count scale ------------------------
emm_trt  <- emmeans::emmeans(m_final, ~ treatment, type = "response")
emm_tbl  <- broom::tidy(emm_trt)

pairs_tbl <- emmeans::contrast(emm_trt, method = "pairwise") %>%
  summary(type = "response", infer = c(TRUE, TRUE)) %>%
  tibble::as_tibble()

# 6) Console output ------------------------------------------------------------
cat("\n--- Community total abundance model (family:", fam_label, ") ---\n")
print(summary(m_final))

cat("\nOmnibus treatment effect:\n"); print(omni_tbl)

cat("\nEstimated means (count scale):\n"); print(emm_tbl)

cat("\nPairwise contrasts (count scale):\n"); print(pairs_tbl)

# Keep key objects around for downstream use/saving
model_total_abundance <- list(
  family   = fam_label,
  poisson  = m_pois,
  final    = m_final,
  overdisp = disp_res,
  omnitab  = omni_tbl,
  coefs    = coef_tbl,
  emmeans  = emm_tbl,
  pairs    = pairs_tbl
)





# ==== 5. Total community: observed vs. nonparametric expected =================

cli::cli_h2("Total community: observed vs. bootstrap-expected")

# 5.0 Reconstruct single-reef totals for treatment = 1 -------------------------
comm_reps <- species_matrix %>%
  left_join(metadata, by = "reef") %>%
  filter(treatment == 1) %>%
  transmute(
    replicate_total = rowSums(across(-c(reef, treatment)))  # single‐reef totals
  )

x1 <- comm_reps$replicate_total
B  <- params$bootstrap_B

# 5.1 Observed summary by treatment -------------------------------------------
obs_df <- species_abundance_treatment %>%
  group_by(treatment) %>%
  summarise(
    total_abundance = sum(mean_abundance),
    se_sum          = sqrt(sum(se^2)),
    lower_obs       = total_abundance - 1.96 * se_sum,
    upper_obs       = total_abundance + 1.96 * se_sum,
    .groups = "drop"
  ) %>%
  mutate(treatment = as.integer(as.character(treatment))) %>%
  filter(treatment %in% c(1,3,6))

# 5.2 Nonparametric bootstrap ribbon + median for k = 3, 6 --------------------
np_ci_comm <- tibble(
  treatment = c(3,6),
  lower_np  = map_dbl(c(3,6), ~ quantile(
    replicate(B, sum(sample(x1, size = .x, replace = TRUE))),
    0.025
  )),
  upper_np  = map_dbl(c(3,6), ~ quantile(
    replicate(B, sum(sample(x1, size = .x, replace = TRUE))),
    0.975
  )),
  median_np = map_dbl(c(3,6), ~ median(
    replicate(B, sum(sample(x1, size = .x, replace = TRUE)))
  ))
)

# 5.3 Plot: observed + NP bootstrap -------------------------------------------
p_obs_np2 <- ggplot(obs_df, aes(x = treatment, y = total_abundance)) +
  # observed
  geom_errorbar(aes(ymin = lower_obs, ymax = upper_obs),
                width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", size = 0.8) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = 3) +
  # NP ribbon & median (tomato)
  geom_ribbon(data = np_ci_comm,
              aes(x = treatment, ymin = lower_np, ymax = upper_np),
              inherit.aes = FALSE,
              fill = "tomato", alpha = 0.3) +
  geom_line(data = np_ci_comm,
            aes(x = treatment, y = median_np, group = 1),
            inherit.aes = FALSE,
            color = "tomato", linetype = "dashed", size = 0.8) +
  scale_x_continuous(breaks = c(1,3,6)) +
  labs(
    # title    = "Observed vs. Bootstrap‐Expected Total Abundance",
    # subtitle = "Steelblue: observed 95% CI; Tomato: bootstrap median & CI",
    x        = "Treatment (Number of Corals)",
    y        = "Total Abundance"
  ) +
  theme_minimal(base_size = 14)

print(p_obs_np2)
ggsave(
  here(paths$out_dir_fig, "community_abundance_observed_bootstrap.png"),
  p_obs_np2,
  width  = params$fig_comm_size[1],
  height = params$fig_comm_size[2],
  dpi    = params$fig_dpi,
  bg     = params$fig_bg
)


# ==== 6. Top species per order: observed vs. NP bootstrap =====================

cli::cli_h2("Focal orders: top species scaling (observed vs. bootstrap)")

# 6.1 Identify top-4 species per focal order -----------------------------------
top_species <- MRBcafi_df %>%
  filter(order %in% params$target_orders, !is.na(species)) %>%
  group_by(order, species) %>%
  summarise(total_count = sum(count, na.rm=TRUE), .groups="drop") %>%
  group_by(order) %>%
  slice_max(total_count, n=4) %>%
  pull(species)

# 6.2 t = 1 counts per species (includes zeros) --------------------------------
species_reps <- species_matrix %>%
  pivot_longer(-reef, names_to="species", values_to="count") %>%
  left_join(metadata, by="reef") %>%
  filter(treatment==1, species %in% top_species)

# 6.3 Observed summary by species & treatment (1, 3, 6) ------------------------
obs_df <- species_abundance_treatment %>%
  filter(species %in% top_species, treatment %in% c(1,3,6)) %>%
  transmute(
    species,
    treatment   = as.integer(as.character(treatment)),
    mean_abund  = mean_abundance,
    lower_obs   = mean_abundance - 1.96 * se,
    upper_obs   = mean_abundance + 1.96 * se
  )

# 6.4 Bootstrap summaries for k = 3, 6 -----------------------------------------
B <- params$bootstrap_B
boot_df <- tidyr::expand_grid(
  species   = top_species,
  treatment = c(3, 6)
) %>%
  mutate(
    sims = map2(
      species, treatment,
      ~ replicate(
        B,
        sum(
          sample(
            species_reps$count[species_reps$species == .x],
            size    = .y,
            replace = TRUE
          )
        )
      )
    ),
    lower_np  = map_dbl(sims, ~ quantile(.x, 0.025)),
    upper_np  = map_dbl(sims, ~ quantile(.x, 0.975)),
    median_np = map_dbl(sims, median)
  ) %>%
  dplyr::select(-sims)

# 6.5 Plot: observed vs. NP bootstrap by species -------------------------------

library(dplyr)
library(ggplot2)
library(patchwork)

# keep label_parsed happy
escape_for_parsed <- function(x) {
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("'", "\\\\'", x, fixed = TRUE)
  x
}

# --- A) Build a robust species → group map using only species we will plot ----
species_in_plot <- union(obs_df$species, boot_df$species)

tax_map <- tibble(species = species_in_plot) %>%
  left_join(
    MRBcafi_df %>% distinct(species, class),
    by = "species"
  ) %>%
  mutate(
    group_order = case_when(
      class == "Actinopterygii" ~ "Fish",
      class == "Malacostraca"   ~ "Crustacean",
      class == "Gastropoda"     ~ "Snail",
      TRUE                      ~ NA_character_
    ),
    group_order = factor(group_order, levels = c("Fish","Crustacean","Snail"))
  ) %>%
  filter(!is.na(group_order)) %>%                       # keep only the 3 focal groups
  mutate(
    species_label = paste0("italic('", escape_for_parsed(species), "')"),
    # nice two-line strip: group on top, species italic below
    panel_label   = paste0("atop('", as.character(group_order), "', ", species_label, ")")
  )

# order panels by group then species
panel_levels <- tax_map %>%
  arrange(group_order, species) %>%
  pull(panel_label)

# --- B) Attach labels to plotting frames (no empties) -------------------------
obs_plot <- obs_df %>%
  inner_join(tax_map %>% dplyr::select(species, panel_label), by = "species") %>%
  mutate(panel = factor(panel_label, levels = panel_levels))

boot_plot <- boot_df %>%
  inner_join(tax_map %>% dplyr::select(species, panel_label), by = "species") %>%
  mutate(panel = factor(panel_label, levels = panel_levels))

# --- C) Expected dashed line = k * mean at treatment 1 ------------------------
baseline_t1 <- obs_plot %>%
  filter(treatment == 1) %>%
  transmute(species, panel, baseline_mean = mean_abund)

exp_line_df <- baseline_t1 %>%
  tidyr::expand_grid(treatment = c(3L, 6L)) %>%
  mutate(expected = baseline_mean * treatment)

# --- D) Per-panel y ranges (include 0; small padding) -------------------------
rng_df <- bind_rows(
  transmute(obs_plot, panel, ymin = pmin(lower_obs, 0), ymax = upper_obs),
  transmute(boot_plot, panel, ymin = pmin(lower_np,  0), ymax = upper_np)
) %>%
  group_by(panel) %>%
  summarise(ymin = min(ymin, na.rm = TRUE),
            ymax = max(ymax, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(pad = 0.02 * pmax(1e-9, ymax - ymin),
         ymin = ymin - pad,
         ymax = ymax + pad)

# panel-wise y-axis breaks (always include 0)
my_breaks <- function(lims) unique(sort(c(pretty(lims, n = 4), 0)))

# --- E) Theme -----------------------------------------------------------------
theme_common <- theme_bw(base_size = 16) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.minor.y = element_blank(),
    panel.grid.major.y = element_line(color = "grey85", linewidth = 0.3),
    axis.title.y       = element_text(size = 18, margin = margin(r = 8)),
    axis.title.x       = element_text(size = 18, margin = margin(t = 8)),
    axis.text          = element_text(size = 14, color = "black"),
    strip.background   = element_blank(),
    strip.text         = element_text(size = 10),
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 0.5),
    plot.tag           = element_text(face = "bold", size = 18),
    plot.tag.position  = c(0.97, 0.98)
  )

# --- F) Plot (wrapped; no empty cells) ----------------------------------------
p_focal_np <- ggplot() +
  geom_blank(data = rng_df, aes(x = 1, y = ymin)) +
  geom_blank(data = rng_df, aes(x = 6, y = ymax)) +
  geom_hline(yintercept = 0, linewidth = 0.3, color = "grey70") +
  # bootstrap ribbon
  geom_ribbon(
    data = boot_plot,
    aes(x = treatment, ymin = lower_np, ymax = upper_np, group = panel),
    fill = "red", alpha = 0.15
  ) +
  # expected k * mean(t=1)
  geom_line(
    data = exp_line_df,
    aes(x = treatment, y = expected, group = panel),
    color = "red", linetype = "dashed", linewidth = 0.9
  ) +
  # observed mean ± 95% CI
  geom_errorbar(
    data = obs_plot,
    aes(x = treatment, ymin = lower_obs, ymax = upper_obs, group = panel),
    width = 0.1, color = "steelblue", linewidth = 0.5
  ) +
  geom_line(
    data = obs_plot,
    aes(x = treatment, y = mean_abund, group = panel),
    color = "steelblue", linewidth = 0.9
  ) +
  geom_point(
    data = obs_plot,
    aes(x = treatment, y = mean_abund),
    color = "steelblue", fill = "steelblue",
    shape = 21, size = 2.7, stroke = 0.5
  ) +
  facet_wrap(~ panel, ncol = 4, scales = "free_y", labeller = ggplot2::label_parsed) +
  scale_x_continuous(breaks = c(1, 3, 6)) +
  scale_y_continuous(breaks = my_breaks, expand = expansion(mult = c(0, 0.02))) +
  labs(x = "Number of corals", y = "Total abundance") +
  theme_common

# Save + preview with tag
outfile <- file.path(paths$out_dir_fig, "focal_order_species_np.png")
ggsave(outfile, p_focal_np, width = 11, height = 8,
       dpi = params$fig_dpi, bg = params$fig_bg)

p_focal_np_labeled <- p_focal_np + patchwork::plot_annotation(tag_levels = "A")
print(p_focal_np_labeled)

outfile_labeled <- file.path(paths$out_dir_fig, "focal_order_species_np_labeled.pdf")
ggsave(outfile_labeled, p_focal_np_labeled, width = 11, height = 8,
       dpi = params$fig_dpi, bg = params$fig_bg)





# 6.6 Top species by order: expected vs. observed table (saved to CSV) ---------
top_species_meta <- MRBcafi_df %>%
  dplyr::select(species, order, family) %>% distinct()

top_species_df <- species_abundance_treatment %>%
  filter(species %in% top_species) %>%
  left_join(top_species_meta, by = "species") %>%
  group_by(species) %>%
  mutate(
    baseline_mean = mean_abundance[treatment == 1][1],
    baseline_se   = se[treatment == 1][1],
    baseline_n    = n[treatment == 1][1]
  ) %>%
  ungroup() %>%
  rowwise() %>%
  mutate(
    t_crit = qt(0.975, df = baseline_n - 1),
    expected_abundance = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean * 3,
      treatment == 6 ~ baseline_mean * 6,
      TRUE ~ NA_real_
    ),
    expected_lower = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean * 3 - t_crit * sqrt(3) * baseline_se,
      treatment == 6 ~ baseline_mean * 6 - t_crit * sqrt(6) * baseline_se,
      TRUE ~ NA_real_
    ),
    expected_upper = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_mean * 3 + t_crit * sqrt(3) * baseline_se,
      treatment == 6 ~ baseline_mean * 6 + t_crit * sqrt(6) * baseline_se,
      TRUE ~ NA_real_
    ),
    lower_ci = mean_abundance - 1.96 * se,
    upper_ci = mean_abundance + 1.96 * se
  ) %>%
  ungroup() %>%
  mutate(
    treatment_num = as.numeric(as.character(treatment)),
    order_species = paste0(order, ": ", species)
  )

readr::write_csv(top_species_df, here(paths$out_dir_data, "top_species_treatment_data.csv"))

cli::cli_alert_success("Saved focal-order top-species table to {here(paths$out_dir_data, 'top_species_treatment_data.csv')}.")




# ==== 7. Richness & Rarefied Richness =========================================

cli::cli_h2("Richness metrics")

# 7.1 Compute reef-level richness and rarefied richness ------------------------
species_richness  <- rowSums(community_matrix > 0)                       # presence/absence
min_sample_size   <- min(rowSums(community_matrix))                       # smallest total count
rarefied_richness <- vegan::rarefy(community_matrix, sample = min_sample_size)

community_summary <- tibble(
  reef              = rownames(community_matrix),
  richness          = species_richness,
  rarefied_richness = rarefied_richness
) %>%
  left_join(metadata, by = "reef")

# 7.2 Summaries & CIs by treatment --------------------------------------------
richness_summary <- community_summary %>%
  group_by(treatment) %>%
  summarise(
    mean_richness = mean(richness, na.rm = TRUE),
    sd_richness   = sd(richness,   na.rm = TRUE),
    n             = dplyr::n(),
    .groups       = "drop"
  ) %>%
  mutate(
    se            = sd_richness / sqrt(n),
    lower_ci      = mean_richness - 1.96 * se,
    upper_ci      = mean_richness + 1.96 * se,
    treatment_num = as.numeric(as.character(treatment))
  )

# Optional “expected” scaling lines (kept for comparability)
baseline_rich_mean <- richness_summary %>% filter(treatment == 1) %>% pull(mean_richness) %>% .[1]
baseline_rich_se   <- richness_summary %>% filter(treatment == 1) %>% pull(se)            %>% .[1]

richness_summary <- richness_summary %>%
  mutate(
    expected_richness = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_rich_mean * 3,
      treatment == 6 ~ baseline_rich_mean * 6,
      TRUE ~ NA_real_
    ),
    expected_lower = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_rich_mean * 3 - 1.96 * (baseline_rich_se * 3),
      treatment == 6 ~ baseline_rich_mean * 6 - 1.96 * (baseline_rich_se * 6),
      TRUE ~ NA_real_
    ),
    expected_upper = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_rich_mean * 3 + 1.96 * (baseline_rich_se * 3),
      treatment == 6 ~ baseline_rich_mean * 6 + 1.96 * (baseline_rich_se * 6),
      TRUE ~ NA_real_
    )
  )

rarefied_summary <- community_summary %>%
  group_by(treatment) %>%
  summarise(
    mean_rarefied = mean(rarefied_richness, na.rm = TRUE),
    sd_rarefied   = sd(rarefied_richness,   na.rm = TRUE),
    n             = dplyr::n(),
    .groups       = "drop"
  ) %>%
  mutate(
    se            = sd_rarefied / sqrt(n),
    lower_ci      = mean_rarefied - 1.96 * se,
    upper_ci      = mean_rarefied + 1.96 * se,
    treatment_num = as.numeric(as.character(treatment))
  )

baseline_rare_mean <- rarefied_summary %>% filter(treatment == 1) %>% pull(mean_rarefied) %>% .[1]
baseline_rare_se   <- rarefied_summary %>% filter(treatment == 1) %>% pull(se)            %>% .[1]

rarefied_summary <- rarefied_summary %>%
  mutate(
    expected_rarefied = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_rare_mean * 3,
      treatment == 6 ~ baseline_rare_mean * 6,
      TRUE ~ NA_real_
    ),
    expected_lower = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_rare_mean * 3 - 1.96 * (baseline_rare_se * 3),
      treatment == 6 ~ baseline_rare_mean * 6 - 1.96 * (baseline_rare_se * 6),
      TRUE ~ NA_real_
    ),
    expected_upper = case_when(
      treatment == 1 ~ NA_real_,
      treatment == 3 ~ baseline_rare_mean * 3 + 1.96 * (baseline_rare_se * 3),
      treatment == 6 ~ baseline_rare_mean * 6 + 1.96 * (baseline_rare_se * 6),
      TRUE ~ NA_real_
    )
  )

# 7.3 Plots (retain original ggplot formatting) --------------------------------
p_richness <- ggplot(richness_summary, aes(x = treatment_num, y = mean_richness)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci),
                width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", size = 1) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = 3) +
  scale_x_continuous(breaks = richness_summary$treatment_num,
                     labels = richness_summary$treatment) +
  labs(
    title = "Observed Species Richness",
    x     = "Treatment (Number of Corals)",
    y     = "Species Richness"
  ) +
  theme_bw(base_size = 16) +
  theme(
    panel.grid.major = element_line(color = "grey85", size = 0.2),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", hjust = 0.5)
  )

p_rarefied <- ggplot(rarefied_summary, aes(x = treatment_num, y = mean_rarefied)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci),
                width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", size = 1) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = 3) +
  scale_x_continuous(breaks = rarefied_summary$treatment_num,
                     labels = rarefied_summary$treatment) +
  labs(
    title = "Rarefied Species Richness",
    x     = "Treatment (Number of Corals)",
    y     = "Rarefied Richness"
  ) +
  theme_bw(base_size = 16) +
  theme(
    panel.grid.major = element_line(color = "grey85", size = 0.2),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold", hjust = 0.5)
  )

print(p_richness)
print(p_rarefied)

# 7.4 Modeling: raw richness (Poisson → NB if overdispersed) -------------------
cli::cli_h2("Modeling raw species richness")

rich_model_df <- community_summary %>%
  mutate(treatment = factor(treatment, levels = c("1","3","6"))) %>%
  filter(!is.na(richness))

m_rich_pois <- glm(richness ~ treatment, family = poisson, data = rich_model_df)
disp_rich   <- performance::check_overdispersion(m_rich_pois)
use_nb_rich <- disp_rich$dispersion_ratio > 1.2 && disp_rich$p < 0.05

if (use_nb_rich) {
  message("Overdispersion detected in richness model; using negative binomial.")
  m_rich   <- MASS::glm.nb(richness ~ treatment, data = rich_model_df)
  fam_rich <- "negative binomial"
} else {
  message("No overdispersion in richness model; using Poisson.")
  m_rich   <- m_rich_pois
  fam_rich <- "poisson"
}

summary(m_rich)
car::Anova(m_rich, type = 3)
emm_rich <- emmeans::emmeans(m_rich, ~ treatment)
pairs_rich <- emmeans::contrast(emm_rich, method = "pairwise")
emm_rich_tbl  <- summary(emm_rich, type = "response") %>% tibble::as_tibble()
pairs_rich_tbl <- summary(pairs_rich, type = "response", infer = c(TRUE, TRUE)) %>% tibble::as_tibble()

# 7.5 Modeling: rarefied richness (Gaussian-ish) -------------------------------
cli::cli_h2("Modeling rarefied richness")

rarefied_model_df <- community_summary %>%
  dplyr::mutate(treatment = factor(treatment, levels = c("1","3","6"))) %>%
  dplyr::filter(!is.na(rarefied_richness))

# Linear model (rarefied richness ~ treatment)
m_rare <- lm(rarefied_richness ~ treatment, data = rarefied_model_df)

# Model & omnibus
summary(m_rare)
omni_rare_tbl <- car::Anova(m_rare, type = 3) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("term")

# Marginal means and pairwise contrasts
# (No response transform needed for lm)
emm_rare      <- emmeans::emmeans(m_rare, ~ treatment)
emm_rare_tbl  <- summary(emm_rare) %>% tibble::as_tibble()

pairs_rare    <- emmeans::contrast(emm_rare, method = "pairwise")
pairs_rare_tbl <- summary(pairs_rare, infer = c(TRUE, TRUE)) %>% tibble::as_tibble()

# (Optional) quick diag
# par(mfrow=c(1,2)); plot(m_rare); par(mfrow=c(1,1))







# ==== 8. Plotting Functions (publication-ready) ================================

cli::cli_h2("Generating figures")

# ------------------------------------------------------------------------------
# 8.0 Prep: Observed vs. nonparametric expected totals (community)
# ------------------------------------------------------------------------------

# t = 1 single-reef totals
x1 <- species_matrix %>%
  left_join(metadata, by = "reef") %>%
  dplyr::filter(treatment == 1) %>%
  transmute(total = rowSums(across(-c(reef, treatment)))) %>%
  pull(total)

set.seed(42)
B <- params$bootstrap_B

# Bootstrap expectations for t = 3 and 6
np_comm_boot <- tibble(
  treatment = c(3, 6),
  median_np = purrr::map_dbl(c(3, 6), ~ median(replicate(B, sum(sample(x1, .x, replace = TRUE))))),
  lower_np  = purrr::map_dbl(c(3, 6), ~ quantile(replicate(B, sum(sample(x1, .x, replace = TRUE))), 0.025)),
  upper_np  = purrr::map_dbl(c(3, 6), ~ quantile(replicate(B, sum(sample(x1, .x, replace = TRUE))), 0.975))
)

# Observed totals with 95% CI
obs_comm <- species_abundance_treatment %>%
  group_by(treatment) %>%
  summarise(
    total_abundance = sum(mean_abundance),
    se_sum          = sqrt(sum(se^2)),
    .groups         = "drop"
  ) %>%
  filter(treatment %in% c(1, 3, 6)) %>%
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
    treatment_num   = treatment,
    total_abundance,
    lower_ci        = lower,
    upper_ci        = upper,
    expected_total  = median_np,
    expected_lower  = lower_np,
    expected_upper  = upper_np
  )

# ---- Common x-axis + theme (shared across all three panels) -------------------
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
    axis.title.y     = element_text(size = 18),
    axis.title.x     = element_text(size = 18),
    axis.text        = element_text(size = 16)
  )

pt_sz <- 4.6   # slightly larger points for visibility

# ------------------------------------------------------------------------------
# 8.1 Community abundance panel
# ------------------------------------------------------------------------------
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

# ------------------------------------------------------------------------------
# 8.2 Species richness panel
# ------------------------------------------------------------------------------

p_rich <- ggplot(richness_summary, aes(x = treatment_num, y = mean_richness)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = pt_sz) +
  labs(y = "Species richness") +
  x_axis_common + theme_common +
  coord_cartesian(ylim = c(0, NA)) +   # <- removed the extra parenthesis here
  theme(axis.title.x = element_blank())

# ------------------------------------------------------------------------------
# 8.3 Rarefied richness panel
# ------------------------------------------------------------------------------
p_rare <- ggplot(rarefied_summary, aes(x = treatment_num, y = mean_rarefied)) +
  geom_errorbar(aes(ymin = lower_ci, ymax = upper_ci), width = 0.1, color = "steelblue") +
  geom_line(color = "steelblue", linewidth = 1) +
  geom_point(shape = 21, fill = "steelblue", color = "black", size = pt_sz) +
  labs(y = "Rarefied richness", x = "Number of corals") +
  x_axis_common + theme_common +
  coord_cartesian(ylim = c(0, NA))

# ------------------------------------------------------------------------------
# 8.4 Stack with consistent right-top panel tags (a/b/c) via cowplot
# ------------------------------------------------------------------------------
library(cowplot)

threepanel <- cowplot::plot_grid(
  p_comm, p_rich, p_rare,
  ncol = 1, align = "v", rel_heights = c(1, 1, 1),
  labels = c("a", "b", "c"),
  label_size = 16, label_fontface = "bold",
  label_x = 0.98, label_y = 0.98, hjust = 1, vjust = 1  # inside, same offset in each panel
)

print(threepanel)

# Save to analysis figures folder
ggsave(
  here::here(paths$out_dir_fig, "three_panel_nonparametric.pdf"),
  threepanel,
  width  = params$fig_threepanel[1],
  height = params$fig_threepanel[2],
  dpi    = params$fig_dpi,
  bg     = params$fig_bg
)

# ALSO save to publication folder as Figure 1
pub_dir <- here::here("output", "figures_mrb", "publication")
dir.create(pub_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(
  file.path(pub_dir, "Figure1.png"),
  threepanel,
  width = 6, height = 10, dpi = 600, bg = "white"
)
ggsave(
  file.path(pub_dir, "Figure1.pdf"),
  threepanel,
  width = 6, height = 10, device = cairo_pdf, bg = "white"
)

cli::cli_alert_success("Saved three-panel figure (analysis + publication Figure 1).")


# =============================================================================
# 9. COMMUNITY SCALING: OBSERVED vs. EXPECTED (Nonparametric Bootstrap)
# =============================================================================

cli::cli_h2("Section 9: Observed vs. Expected Abundance by Treatment")

# ---- 9.0: Long-format community data (reuse existing species_matrix/metadata)

comm_long <- species_matrix %>%
  tidyr::pivot_longer(-reef, names_to = "species", values_to = "abundance") %>%
  left_join(metadata, by = "reef") %>%
  filter(!is.na(abundance)) %>%
  mutate(
    # ensure comparable numeric treatment for filtering/joins later
    treatment = as.integer(as.character(treatment))
  )

# ---- 9.1: Identify Top 30 Most Abundant Species -----------------------------

top30_species <- comm_long %>%
  group_by(species) %>%
  summarise(total_abundance = sum(abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total_abundance)) %>%
  slice_head(n = 30) %>%
  pull(species)

# ---- 9.2: Observed Means and 95% CIs by Treatment ---------------------------

obs_summary_all <- comm_long %>%
  filter(species %in% top30_species, treatment %in% c(3, 6)) %>%
  group_by(species, treatment) %>%
  summarise(
    observed_mean = mean(abundance),
    observed_sd   = sd(abundance),
    n             = n(),
    lower_obs     = observed_mean - 1.96 * (observed_sd / sqrt(n)),
    upper_obs     = observed_mean + 1.96 * (observed_sd / sqrt(n)),
    .groups = "drop"
  )

# ---- 9.3: Expected Means from Treatment 1 (Nonparametric Bootstrap) ---------

B <- params$bootstrap_B

resamp_sum <- function(k, sim_data, B) {
  replicate(B, sum(sample(sim_data, size = k, replace = TRUE)))
}

boot_results_all <- comm_long %>%
  filter(species %in% top30_species, treatment == 1) %>%
  group_by(species) %>%
  summarise(
    boot_3 = list(resamp_sum(3, abundance, B)),
    boot_6 = list(resamp_sum(6, abundance, B)),
    .groups = "drop"
  ) %>%
  mutate(
    expected_median_3 = purrr::map_dbl(boot_3, median),
    expected_lower_3  = purrr::map_dbl(boot_3, ~ quantile(.x, 0.025)),
    expected_upper_3  = purrr::map_dbl(boot_3, ~ quantile(.x, 0.975)),
    expected_median_6 = purrr::map_dbl(boot_6, median),
    expected_lower_6  = purrr::map_dbl(boot_6, ~ quantile(.x, 0.025)),
    expected_upper_6  = purrr::map_dbl(boot_6, ~ quantile(.x, 0.975))
  ) %>%
  dplyr::select(-boot_3, -boot_6)

# ---- 9.4: Merge Observed and Expected ---------------------------------------

combined_results <- obs_summary_all %>%
  left_join(boot_results_all, by = "species") %>%
  mutate(
    expected_median = dplyr::if_else(treatment == 3, expected_median_3, expected_median_6),
    expected_lower  = dplyr::if_else(treatment == 3, expected_lower_3,  expected_lower_6),
    expected_upper  = dplyr::if_else(treatment == 3, expected_upper_3,  expected_upper_6),
    direction = dplyr::case_when(
      upper_obs < expected_lower ~ "Below Expected",
      lower_obs > expected_upper ~ "Above Expected",
      TRUE                       ~ "Proportional"
    ),
    diff = observed_mean - expected_median,
    sig  = direction != "Proportional"
  )

# ---- 9.5: Tidy summary table (gt) -------------------------------------------

summary_table_all <- combined_results %>%
  arrange(desc(sig), desc(abs(diff))) %>%
  mutate(
    observed_mean   = round(observed_mean, 2),
    observed_sd     = round(observed_sd, 2),
    lower_obs       = round(lower_obs, 2),
    upper_obs       = round(upper_obs, 2),
    expected_median = round(expected_median, 2),
    expected_lower  = round(expected_lower, 2),
    expected_upper  = round(expected_upper, 2),
    diff            = round(diff, 2)
  ) %>%
  dplyr::select(
    species, treatment,
    observed_mean, observed_sd, lower_obs, upper_obs,
    expected_median, expected_lower, expected_upper,
    diff, direction, sig
  ) %>%
  gt::gt() %>%
  gt::cols_label(
    species         = "Species",
    treatment       = "Treatment",
    observed_mean   = "Observed Mean",
    observed_sd     = "Observed SD",
    lower_obs       = "Obs CI Lower",
    upper_obs       = "Obs CI Upper",
    expected_median = "Expected Median",
    expected_lower  = "Exp CI Lower",
    expected_upper  = "Exp CI Upper",
    diff            = "Δ (Obs - Exp)",
    direction       = "Direction",
    sig             = "Significant"
  ) %>%
  gt::data_color(
    columns = diff,
    fn = scales::col_bin(
      palette = c("steelblue", "grey90", "tomato"),
      domain = NULL,
      bins = c(-Inf, -1, 1, Inf)
    )
  ) %>%
  gt::sub_missing(columns = everything(), missing_text = "–")

# ---- 9.6: Save CSV and PDF table --------------------------------------------

readr::write_csv(combined_results, here::here(paths$out_dir_data, "top30_observed_vs_expected_all.csv"))

gt::gtsave(
  summary_table_all,
  filename = here::here(paths$out_dir_fig, "top30_observed_vs_expected_all.pdf")
)

summary_table_all

# =============================================================================
# 9.7: Visualization – Observed vs. Expected Abundance by Species (1, 3, 6)
# =============================================================================

cli::cli_h3("Section 9.7: Per-species plots with observed & bootstrap expected")

# Include treatment 1 for observed lines
obs_summary_all_extended <- comm_long %>%
  filter(species %in% top30_species, treatment %in% c(1, 3, 6)) %>%
  group_by(species, treatment) %>%
  summarise(
    observed_mean = mean(abundance),
    observed_sd   = sd(abundance),
    n             = n(),
    .groups = "drop"
  )

# Combine observed with expected ribbons for plotting
plot_data <- combined_results %>%
  bind_rows(
    obs_summary_all_extended %>%
      filter(treatment == 1) %>%
      mutate(
        expected_median = NA_real_,
        expected_lower  = NA_real_,
        expected_upper  = NA_real_,
        direction       = "Observed only",
        diff            = NA_real_,
        sig             = FALSE
      )
  ) %>%
  arrange(species, treatment)

# Build list of species-specific plots
species_plot_list <- plot_data %>%
  # order panels by effect size (optional)
  mutate(species = forcats::fct_reorder(species, dplyr::desc(abs(diff)), .na_rm = TRUE)) %>%
  group_split(species) %>%
  purrr::map(~ {
    df <- .
    expected_df <- df %>%
      filter(treatment %in% c(3, 6)) %>%
      dplyr::select(treatment, expected_median, expected_lower, expected_upper)
    
    ymax <- max(
      df$observed_mean + 1.96 * df$observed_sd / sqrt(df$n),
      expected_df$expected_upper,
      na.rm = TRUE
    ) * 1.1
    
    ggplot(df, aes(x = treatment)) +
      # Observed mean ± 95% CI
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
      # Expected ribbon + median line (only for 3 and 6)
      geom_ribbon(
        data = expected_df,
        aes(x = treatment, ymin = expected_lower, ymax = expected_upper),
        inherit.aes = FALSE,
        fill = "tomato", alpha = 0.3
      ) +
      geom_line(
        data = expected_df,
        aes(x = treatment, y = expected_median, group = 1),
        inherit.aes = FALSE,
        color = "tomato", linetype = "dashed", linewidth = 0.8
      ) +
      scale_x_continuous(breaks = c(1, 3, 6)) +
      labs(
        title = paste0("Species: ", unique(df$species)),
        x     = "Treatment (Number of Corals)",
        y     = "Abundance"
      ) +
      theme_minimal(base_size = 14) +
      theme(plot.title = element_text(face = "bold")) +
      coord_cartesian(ylim = c(0, ymax))
  })

# ---- 9.8: Save all species plots to a single PDF -----------------------------

fs::dir_create(paths$out_dir_fig)

# Save all 30 species to PDF for analysis
pdf(here::here(paths$out_dir_fig, "species_observed_vs_expected.pdf"),
    width = 7, height = 5)
purrr::walk(species_plot_list, print)
dev.off()

# ALSO export Figure 2 to publication folder (top 12 species: 4 per major taxon)
library(patchwork)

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

ggsave(
  file.path(pub_dir, "Figure2.png"),
  figure2,
  width = 10, height = 13, dpi = 600, bg = "white"
)
ggsave(
  file.path(pub_dir, "Figure2.pdf"),
  figure2,
  width = 10, height = 13, device = cairo_pdf, bg = "white"
)

cli::cli_alert_success("Saved species plots (analysis PDF + publication Figure 2).")






# ==== 10. Save Outputs ----------------------------------------------------------

cli::cli_h2("Saving figures & objects")

# Helper
save_plot <- function(plot, filename, width, height) {
  ggplot2::ggsave(
    filename = filename,
    plot     = plot,
    width    = width,
    height   = height,
    dpi      = params$fig_dpi,
    bg       = params$fig_bg
  )
}

# -- Figures that exist in this script ------------------------------------------
# Section 8 saved the three-panel already; we'll re-save singles here for convenience.
if (exists("p1")) {
  save_plot(
    p1,
    file.path(paths$out_dir_fig, "community_total_abundance.png"),
    params$fig_comm_size[1], params$fig_comm_size[2]
  )
}

if (exists("p_richness")) {
  save_plot(
    p_richness,
    file.path(paths$out_dir_fig, "species_richness.png"),
    params$fig_comm_size[1], params$fig_comm_size[2]
  )
}

if (exists("p_rarefied")) {
  save_plot(
    p_rarefied,
    file.path(paths$out_dir_fig, "rarefied_richness.png"),
    params$fig_comm_size[1], params$fig_comm_size[2]
  )
}

# Focal-order bootstrap panel (saved in Section 6 already; skip unless you want a second copy)
# if (exists("p_focal_np")) {
#   save_plot(
#     p_focal_np,
#     file.path(paths$out_dir_fig, "focal_order_species_np.png"),
#     params$fig_orders_size[1], params$fig_orders_size[2]
#   )
# }

# -- Data artifacts already saved in earlier sections ---------------------------
# - Section 6: top_species_treatment_data.csv
# - Section 8: three_panel_nonparametric.png
# - Section 9: top30_observed_vs_expected_all.csv, top30_observed_vs_expected_all.pdf,
#              species_observed_vs_expected.pdf

# -- Save key R objects for reuse -----------------------------------------------
objs_to_save <- list()

if (exists("community_abundance")) objs_to_save$community_abundance <- community_abundance
if (exists("richness_summary"))    objs_to_save$richness_summary    <- richness_summary
if (exists("rarefied_summary"))    objs_to_save$rarefied_summary    <- rarefied_summary
if (exists("top_species_df"))      objs_to_save$top_species_df      <- top_species_df
if (exists("combined_results"))    objs_to_save$combined_results    <- combined_results
# Optional: model outputs from Section 4
if (exists("omni_tbl"))            objs_to_save$omni_tbl            <- omni_tbl
if (exists("coef_tbl"))            objs_to_save$coef_tbl            <- coef_tbl
if (exists("emm_tbl"))             objs_to_save$emm_tbl             <- emm_tbl
if (exists("pairs_tbl"))           objs_to_save$pairs_tbl           <- pairs_tbl

saveRDS(
  objs_to_save,
  file = file.path(paths$out_dir_obj, "mrb_comm_summaries.rds")
)

# ==== 10B. Session Info --------------------------------------------------------
sink(file.path(paths$out_dir_obj, "sessionInfo_05_MRB_comm.txt"))
print(sessionInfo())
sink()

cli::cli_alert_success("Saved figures, key objects (RDS), and session info.")


















#graveyard

# 
# 
# # ==== 4.5 Methodological Intuition: CI Comparison via Simulation ===========
# cli::cli_h2("4.5 CI comparison — parametric vs. nonparametric vs. NB (simulated)")
# 
# # compute empirical mean total (t = 1) so baseline_total exists
# comm_reps_sim <- species_matrix %>%
#   left_join(metadata, by = "reef") %>%
#   filter(treatment == 1) %>%
#   transmute(total_abundance = rowSums(across(-c(reef, treatment))))
# baseline_total <- mean(comm_reps_sim$total_abundance)
# 
# library(fitdistrplus)  # for fitdist()
# 
# # ---- Simulate NB‐distributed reef totals (baseline treatment) ---------------
# nb_size_sim <- 5                      # overdispersion
# nb_mu_sim   <- baseline_total        # empirical mean of t=1
# n_reefs_sim <- 20                    # simulated replicates
# sim_data    <- rnbinom(n_reefs_sim,
#                        size = nb_size_sim,
#                        mu   = nb_mu_sim)
# 
# # ---- Empirical baseline summary (observed t=1) -----------------------------
# mu_hat <- mean(sim_data)                     # sample mean
# sd_hat <- sd(sim_data)                       # sample sd
# se_hat <- sd_hat / sqrt(n_reefs_sim)         # sample SE
# ci_base <- mu_hat + c(-1.96, 1.96) * se_hat   # observed 95% CI at t=1
# 
# # ---- Fit distributions to sim_data & overlay fits with AICs ------------------
# 
# # fit candidate distributions
# fit_norm    <- fitdistrplus::fitdist(sim_data, "norm",   method = "mme")
# norm_mu     <- fit_norm$estimate[["mean"]]
# norm_sd     <- fit_norm$estimate[["sd"]]
# 
# fit_nb      <- fitdistrplus::fitdist(sim_data, "nbinom", method = "mme")
# nb_size_fit <- fit_nb$estimate[["size"]]
# nb_mu_fit   <- fit_nb$estimate[["mu"]]
# 
# # compute AICs
# aic_norm <- AIC(fit_norm)
# aic_nb   <- AIC(fit_nb)
# 
# # prepare data frames for plotting
# x_cont   <- seq(min(sim_data), max(sim_data), length.out = 200)
# df_norm  <- tibble(
#   x    = x_cont,
#   y    = dnorm(x_cont, mean = norm_mu, sd = norm_sd),
#   dist = "Normal"
# )
# 
# x_int    <- seq(floor(min(sim_data)), ceiling(max(sim_data)))
# df_nb    <- tibble(
#   x    = x_int,
#   y    = dnbinom(x_int, size = nb_size_fit, mu = nb_mu_fit),
#   dist = "NegBinom"
# )
# 
# # plot
# ggplot(tibble(x = sim_data), aes(x)) +
#   geom_histogram(aes(y = ..density..),
#                  bins      = 15,
#                  fill      = "grey90",
#                  color     = "black") +
#   # Normal density
#   geom_line(data = df_norm,
#             aes(x = x, y = y, color = dist, linetype = dist),
#             size = 1) +
#   # NB pmf
#   geom_point(data = df_nb,
#              aes(x = x, y = y, color = dist),
#              size = 2) +
#   geom_line(data = df_nb,
#             aes(x = x, y = y, color = dist),
#             size = 1) +
#   scale_color_manual(
#     name   = "Fit",
#     values = c(Normal = "tomato", NegBinom = "purple")
#   ) +
#   scale_linetype_manual(
#     name   = "Fit",
#     values = c(Normal = "dashed", NegBinom = "solid")
#   ) +
#   labs(
#     title    = "Simulated t = 1 Reef Totals: Distribution Fits",
#     subtitle = paste0(
#       "AIC(Normal) = ", round(aic_norm, 1),
#       ";  AIC(NB) = ", round(aic_nb, 1)
#     ),
#     x        = "Abundance per Reef (simulated t = 1)",
#     y        = "Density"
#   ) +
#   theme_minimal(base_size = 14)
# 
# 
# # ---- CIs for k = 3,6 under each strategy ------------------------------------
# B <- 10000
# 
# ## 1) Parametric (Normal‐fit)
# #    Sum of k iid Normal(μ,σ) is Normal(kμ, √k σ)
# ci_norm_fit_3 <- qnorm(c(0.025,0.975),
#                        mean = 3*norm_mu,
#                        sd   = sqrt(3)*norm_sd)
# ci_norm_fit_6 <- qnorm(c(0.025,0.975),
#                        mean = 6*norm_mu,
#                        sd   = sqrt(6)*norm_sd)
# 
# ## 2) Nonparametric
# resamp_sum <- function(k) {
#   replicate(B, sum(sample(sim_data, size = k, replace = TRUE)))
# }
# ci_np_3 <- quantile(resamp_sum(3), c(0.025,0.975))
# ci_np_6 <- quantile(resamp_sum(6), c(0.025,0.975))
# 
# ## 3) Parametric NB
# boot_nb    <- rnbinom(B * 6, size = nb_size_fit, mu = nb_mu_fit)
# boot_mat   <- matrix(boot_nb, ncol = 6)
# ci_nb_3    <- quantile(rowSums(boot_mat[,1:3]), c(0.025,0.975))
# ci_nb_6    <- quantile(rowSums(boot_mat),       c(0.025,0.975))
# 
# # ---- Build tidy summary table (including baseline) --------------------------
# ci_tbl <- tibble(
#   method    = rep(
#     c("Baseline (t=1)",
#       "Parametric (Normal-fit)",
#       "Nonparametric",
#       "Parametric (NB)"),
#     times = c(1, 2, 2, 2)
#   ),
#   treatment = c(
#     1,
#     3, 6,      # Normal-fit
#     3, 6,      # Nonparametric
#     3, 6       # NB
#   ),
#   lower     = c(
#     ci_base[1],
#     ci_norm_fit_3[1], ci_norm_fit_6[1],
#     ci_np_3[1],       ci_np_6[1],
#     ci_nb_3[1],       ci_nb_6[1]
#   ),
#   upper     = c(
#     ci_base[2],
#     ci_norm_fit_3[2], ci_norm_fit_6[2],
#     ci_np_3[2],       ci_np_6[2],
#     ci_nb_3[2],       ci_nb_6[2]
#   ),
#   expected  = c(
#     mu_hat,
#     norm_mu * c(3,6),
#     mu_hat  * c(3,6),
#     mu_hat  * c(3,6)
#   )
# )
# 
# # ---- Plot CI comparison ----------------------------------------------------
# p_ci_compare <- ggplot(ci_tbl,
#                        aes(x = factor(treatment),
#                            y = expected,
#                            ymin = lower,
#                            ymax = upper,
#                            color = method)) +
#   geom_pointrange(position = position_dodge(0.6), size = 0.8) +
#   scale_color_manual(values = c(
#     "Baseline (t=1)"           = "steelblue",
#     "Parametric (Normal-fit)"  = "tomato",
#     "Nonparametric"            = "darkorange",
#     "Parametric (NB)"          = "purple"
#   )) +
#   labs(
#     title    = "CI Comparison: Parametric vs. Nonparametric vs. NB (Simulated)",
#     subtitle = paste(
#       "Baseline (t=1) observed ±1.96×SE;",
#       "Parametric (Normal-fit): Normal(", round(norm_mu,1), ",", round(norm_sd,1),");",
#       "Nonparametric: resampling;",
#       "NB: NegBinom(", round(nb_size_fit,1),",", round(nb_mu_fit,1),")"
#     ),
#     x     = "Treatment (Number of Corals)",
#     y     = "Total Abundance",
#     color = "Method"
#   ) +
#   theme_minimal(base_size = 14)
# 
# print(p_ci_compare)
# ggsave(
#   here(paths$out_dir_fig, "simulated_CI_comparison.png"),
#   p_ci_compare,
#   width = 8, height = 5,
#   dpi   = params$fig_dpi,
#   bg    = params$fig_bg
# )
# 
# # ---- Print summary table ---------------------------------------------------
# cli::cli_h3("Simulated CI comparison")
# ci_tbl %>%
#   mutate(across(where(is.numeric), round, 1)) %>%
#   print(n = Inf)
# 
# 
# 
# 
# 
# 
# # ==== 4.6 Distribution fitting & manual AIC/AICc comparison on t = 1 reef totals =====
# cli::cli_h2("4.6 Distribution fitting & AIC/AICc comparison on t = 1 reef totals")
# 
# library(fitdistrplus)  # for fitdist()
# library(dplyr)
# library(ggplot2)
# library(gt)
# 
# # --- extract observed t=1 reef totals -----------------------------------------
# comm_reps <- species_matrix %>%
#   left_join(metadata, by = "reef") %>%
#   filter(treatment == 1) %>%
#   transmute(total = rowSums(across(-c(reef, treatment))))
# 
# x_obs  <- comm_reps$total
# n_obs  <- length(x_obs)
# 
# # --- fit candidate distributions -----------------------------------------------
# fit_norm  <- fitdist(x_obs, "norm",   method = "mme")
# fit_pois  <- fitdist(x_obs, "pois",   method = "mme")
# fit_nb    <- fitdist(x_obs, "nbinom", method = "mme")
# fit_gamma <- fitdist(x_obs, "gamma",  method = "mme")
# 
# # --- manual AICc ---------------------------------------------------------------
# k_norm   <- 2   # mean, sd
# k_pois   <- 1   # lambda
# k_nb     <- 2   # size, mu
# k_gamma  <- 2   # shape, rate
# 
# aicc_manual <- tibble(
#   Distribution = c("Normal", "Poisson", "NegBinom", "Gamma"),
#   k            = c(k_norm,  k_pois,  k_nb,     k_gamma),
#   AIC          = c(
#     AIC(fit_norm),
#     AIC(fit_pois),
#     AIC(fit_nb),
#     AIC(fit_gamma)
#   )
# ) %>%
#   mutate(
#     AICc = AIC + 2 * k * (k + 1) / (n_obs - k - 1)
#   ) %>%
#   arrange(AICc)
# 
# # --- print as gt table ---------------------------------------------------------
# aicc_manual %>%
#   gt() %>%
#   fmt_number(
#     columns = vars(AIC, AICc),
#     decimals = 1
#   ) %>%
#   cols_label(
#     Distribution = "Distribution",
#     k            = "n params",
#     AIC          = "AIC",
#     AICc         = "AICc"
#   ) %>%
#   tab_header(
#     title = "AIC / AICc Comparison of Fitted Distributions",
#     subtitle = "Based on t = 1 Reef Totals"
#   ) %>%
#   opt_align_table_header("left") %>%
#   fmt_markdown(columns = TRUE) -> aic_table
# 
# print(aic_table)
# 
# cli::cli_alert_success(
#   "Best by AICc: {aicc_manual$Distribution[1]} (AICc = {round(aicc_manual$AICc[1],1)})"
# )
# 
# # --- prepare data for plotting -------------------------------------------------
# x_grid <- seq(min(x_obs), max(x_obs))
# 
# df_norm  <- tibble(
#   x    = x_grid,
#   y    = dnorm(x_grid,
#                mean = fit_norm$estimate[["mean"]],
#                sd   = fit_norm$estimate[["sd"]]),
#   dist = "Normal"
# )
# df_pois <- tibble(
#   x    = x_grid,
#   y    = dpois(x_grid, lambda = fit_pois$estimate[["lambda"]]),
#   dist = "Poisson"
# )
# df_nb <- tibble(
#   x    = x_grid,
#   y    = dnbinom(x_grid,
#                  size = fit_nb$estimate[["size"]],
#                  mu   = fit_nb$estimate[["mu"]]),
#   dist = "NegBinom"
# )
# df_gamma <- tibble(
#   x    = x_grid,
#   y    = dgamma(x_grid,
#                 shape = fit_gamma$estimate[["shape"]],
#                 rate  = fit_gamma$estimate[["rate"]]),
#   dist = "Gamma"
# )
# 
# df_fits <- bind_rows(df_norm, df_pois, df_nb, df_gamma)
# 
# # --- plot histogram + fitted curves with legend -------------------------------
# ggplot() +
#   geom_histogram(aes(x = x_obs, y = ..density..),
#                  bins = 15, fill = "grey90", color = "black") +
#   geom_line(
#     data = df_fits,
#     aes(
#       x = case_when(
#         dist == "NegBinom" ~ x - 1,
#         dist == "Gamma"    ~ x + 1,
#         TRUE               ~ x
#       ),
#       y = y,
#       color = dist,
#       linetype = dist
#     ),
#     size = 1
#   ) +
#   scale_color_manual(
#     name   = "Fit",
#     values = c(
#       "Normal"   = "tomato",
#       "Poisson"  = "steelblue",
#       "NegBinom" = "purple",
#       "Gamma"    = "darkgreen"
#     )
#   ) +
#   scale_linetype_manual(
#     name   = "Fit",
#     values = c(
#       "Normal"   = "dashed",
#       "Poisson"  = "solid",
#       "NegBinom" = "solid",
#       "Gamma"    = "solid"
#     )
#   ) +
#   labs(
#     title    = "t = 1 Reef Totals: Fitted Distributions",
#     subtitle = paste(
#       "Best by AICc:", aicc_manual$Distribution[1],
#       "(AICc =", round(aicc_manual$AICc[1], 1), ")"
#     ),
#     x = "Total Abundance per Reef (t = 1)",
#     y = "Density"
#   ) +
#   theme_minimal(base_size = 14)


# # ==== 5.1 Expected scaling — community totals & focal‐order species =====
# cli::cli_h2("5.1 Expected scaling — community totals & focal‐order species")
# 
# library(fitdistrplus)
# library(dplyr)
# library(ggplot2)
# library(here)
# 
# # 5.1.1 Community: single‐reef totals (treatment == 1)
# comm_reps <- species_matrix %>%
#   left_join(metadata, by = "reef") %>%
#   filter(treatment == 1) %>%
#   transmute(replicate_total = rowSums(across(-c(reef, treatment))))
# 
# x1            <- comm_reps$replicate_total
# baseline_mean <- mean(x1)
# baseline_se   <- sd(x1) / sqrt(length(x1))
# B             <- params$bootstrap_B
# 
# # 5.1.2 Fit NB & Gamma to t=1 data (method‐of‐moments)
# fit_nb_comm      <- fitdist(x1, "nbinom", method = "mme")
# nb_size_comm     <- fit_nb_comm$estimate[["size"]]
# nb_mu_comm       <- fit_nb_comm$estimate[["mu"]]
# p_nb_comm        <- nb_size_comm / (nb_size_comm + nb_mu_comm)
# 
# fit_gam_comm     <- fitdist(x1, "gamma", method = "mme")
# gam_shape_comm   <- fit_gam_comm$estimate[["shape"]]
# gam_rate_comm    <- fit_gam_comm$estimate[["rate"]]
# 
# 
# # ==== 5.1.3 Plot t=1 histogram + fitted Normal, NB & Gamma densities (best‐AIC annotated) ====
# 
# library(fitdistrplus)
# library(ggplot2)
# library(dplyr)
# 
# # your data
# x1 <- comm_reps$replicate_total
# 
# # 1) fit Normal by MLE so we get a log‐lik & AIC
# fit_norm_comm <- fitdist(x1, "norm",   method = "mle")
# norm_mean     <- fit_norm_comm$estimate[["mean"]]
# norm_sd       <- fit_norm_comm$estimate[["sd"]]
# aic_norm      <- AIC(fit_norm_comm)
# 
# # 2) NB was already fit with method="mme" but we can still compute AIC on that object
# aic_nb_comm   <- AIC(fit_nb_comm)
# 
# # 3) Gamma likewise
# aic_gam_comm  <- AIC(fit_gam_comm)
# 
# # pick best
# aics <- c(Normal = aic_norm,
#           NegBinom = aic_nb_comm,
#           Gamma    = aic_gam_comm)
# best_dist <- names(which.min(aics))
# best_val  <- aics[best_dist]
# 
# # build curve data
# df_norm <- tibble(
#   x    = seq(min(x1), max(x1), length.out = 200),
#   y    = dnorm(x, mean = norm_mean, sd = norm_sd),
#   dist = "Normal"
# )
# df_nb   <- tibble(
#   x    = seq(min(x1), max(x1)),
#   y    = dnbinom(x, size = nb_size_comm, mu = nb_mu_comm),
#   dist = "NegBinom"
# )
# df_gam  <- tibble(
#   x    = seq(min(x1), max(x1), length.out = 200),
#   y    = dgamma(x, shape = gam_shape_comm, rate = gam_rate_comm),
#   dist = "Gamma"
# )
# df_fits <- bind_rows(df_norm, df_nb, df_gam)
# 
# # plot
# ggplot(tibble(x = x1), aes(x)) +
#   geom_histogram(aes(y = ..density..),
#                  bins  = 15,
#                  fill  = "grey90",
#                  color = "black") +
#   geom_line(data = df_fits,
#             aes(x = x, y = y, color = dist, linetype = dist),
#             size = 1) +
#   scale_color_manual(name = "Fit",
#                      values = c(
#                        Normal   = "tomato",
#                        NegBinom = "purple",
#                        Gamma    = "darkgreen"
#                      )) +
#   scale_linetype_manual(name = "Fit",
#                         values = c(
#                           Normal   = "dashed",
#                           NegBinom = "solid",
#                           Gamma    = "solid"
#                         )) +
#   labs(
#     title    = "t = 1 Reef Totals: Data + Fitted Distributions",
#     subtitle = sprintf("Best by AIC: %s (AIC = %.1f)", best_dist, best_val),
#     x        = "Total Abundance per Reef",
#     y        = "Density"
#   ) +
#   theme_minimal(base_size = 14)
# 
# 
# 
# 
# 
# 
# # ==== 5.1 Expected scaling — community totals & focal‐order species =====
# cli::cli_h2("5.1 Expected scaling — community totals & focal‐order species")
# 
# library(dplyr)
# library(ggplot2)
# library(fitdistrplus)
# library(here)
# 
# # 5.1.1 Community: single‐reef totals (treatment == 1)
# comm_reps <- species_matrix %>%
#   left_join(metadata, by = "reef") %>%
#   filter(treatment == 1) %>%
#   mutate(
#     replicate_total = rowSums(across(-c(reef, treatment)))
#   ) %>%
#   dplyr::select(replicate_total)
# 
# # x1: numeric vector of single‐reef total abundances
# x1            <- comm_reps$replicate_total  
# baseline_mean <- mean(x1)          # mean per single reef
# baseline_sd   <- sd(x1)            # sd per single reef
# B             <- params$bootstrap_B  # bootstrap iterations
# 
# # 5.1.2 Fit NB & Gamma to t=1 data (method‐of‐moments)
# fit_nb_comm    <- fitdist(x1, "nbinom", method = "mme")
# nb_size_comm   <- fit_nb_comm$estimate[["size"]]
# nb_mu_comm     <- fit_nb_comm$estimate[["mu"]]
# p_nb_comm      <- nb_size_comm / (nb_size_comm + nb_mu_comm)
# 
# fit_gam_comm   <- fitdist(x1, "gamma", method = "mme")
# gam_shape_comm <- fit_gam_comm$estimate[["shape"]]
# gam_rate_comm  <- fit_gam_comm$estimate[["rate"]]
# 
# # 5.1.3 Build CI table for treatments 3 & 6 under four methods
# k_vec <- c(3, 6)
# ci_expected <- tidyr::expand_grid(
#   treatment = k_vec,
#   method    = c("Param Normal", "Bootstrap NP", "Param NB", "Param Gamma")
# ) %>%
#   rowwise() %>%
#   mutate(
#     expected = baseline_mean * treatment,
#     lower = case_when(
#       method == "Param Normal" ~ expected - 1.96 * baseline_sd * sqrt(treatment),
#       method == "Bootstrap NP" ~ {
#         sm <- replicate(B, sum(sample(x1, size = treatment, replace = TRUE)))
#         quantile(sm, 0.025)
#       },
#       method == "Param NB" ~ {
#         sm <- rnbinom(B,
#                       size = nb_size_comm * treatment,
#                       prob = p_nb_comm)
#         quantile(sm, 0.025)
#       },
#       method == "Param Gamma" ~ {
#         qg <- qgamma(c(0.025, 0.975),
#                      shape = gam_shape_comm * treatment,
#                      rate  = gam_rate_comm)
#         qg[1]
#       }
#     ),
#     upper = case_when(
#       method == "Param Normal" ~ expected + 1.96 * baseline_sd * sqrt(treatment),
#       method == "Bootstrap NP" ~ {
#         sm <- replicate(B, sum(sample(x1, size = treatment, replace = TRUE)))
#         quantile(sm, 0.975)
#       },
#       method == "Param NB" ~ {
#         sm <- rnbinom(B,
#                       size = nb_size_comm * treatment,
#                       prob = p_nb_comm)
#         quantile(sm, 0.975)
#       },
#       method == "Param Gamma" ~ {
#         qg <- qgamma(c(0.025, 0.975),
#                      shape = gam_shape_comm * treatment,
#                      rate  = gam_rate_comm)
#         qg[2]
#       }
#     )
#   ) %>%
#   ungroup() %>%
#   dplyr::select(treatment, method, expected, lower, upper)
# 
# # 5.1.4 Compute observed total abundance + 95% CI for t = 1, 3, 6
# obs_comm <- species_abundance_treatment %>%
#   group_by(treatment) %>%
#   summarise(
#     total_abundance = sum(mean_abundance),
#     se_sum          = sqrt(sum(se^2)),
#     .groups         = "drop"
#   ) %>%
#   filter(treatment %in% c(1,3,6)) %>%
#   mutate(
#     method   = "Observed",
#     expected = total_abundance,
#     lower    = expected - 1.96 * se_sum,
#     upper    = expected + 1.96 * se_sum
#   ) %>%
#   dplyr::select(treatment, method, expected, lower, upper)
# 
# # bind observed + expected
# ci_comm_full <- bind_rows(obs_comm, ci_expected)
# 
# # 5.1.5 Plot community totals
# p_comm_total <- ggplot(ci_comm_full, aes(
#   x     = factor(treatment),
#   y     = expected,
#   ymin  = lower,
#   ymax  = upper,
#   color = method
# )) +
#   geom_pointrange(position = position_dodge(0.6), size = 0.8) +
#   scale_color_manual(values = c(
#     Observed       = "steelblue",
#     "Param Normal" = "tomato",
#     "Bootstrap NP" = "darkorange",
#     "Param NB"     = "purple",
#     "Param Gamma"  = "darkgreen"
#   )) +
#   labs(
#     title    = "Observed vs. Expected Total Abundance (Community)",
#     subtitle = paste(
#       "Observed (steelblue); Param Normal (tomato);",
#       "Bootstrap NP (darkorange); Param NB (purple); Param Gamma (darkgreen)"
#     ),
#     x     = "Treatment (Number of Corals)",
#     y     = "Total Abundance",
#     color = "Method"
#   ) +
#   theme_minimal(base_size = 14)
# 
# print(p_comm_total)
# ggsave(
#   here(paths$out_dir_fig, "community_abundance_expected.png"),
#   p_comm_total,
#   width  = params$fig_comm_size[1],
#   height = params$fig_comm_size[2],
#   dpi    = params$fig_dpi,
#   bg     = params$fig_bg
# )

