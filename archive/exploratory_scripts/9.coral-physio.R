# =============================================================================
# 9.coral-physio.R: Merge Physiological Data with Coral Growth and Explore Metrics
# Author: Adrian Stier
# Date: 2025-04-21
# =============================================================================

# ------------------------------------------------------------
# 1. Load Required Libraries
# ------------------------------------------------------------
pkgs <- c(
  "tidyverse", "here", "readxl", "GGally", "broom",
  "vegan", "ape", "ggrepel", "patchwork", "glue",
  "tibble", "ggpubr", "forcats"
)
invisible(lapply(pkgs, require, character.only = TRUE))

# ------------------------------------------------------------
# 2. Get coral_growth from 6a.Coral.R (use cache if available)
# ------------------------------------------------------------
cg_paths <- list(
  rds = here("data", "processed", "coral_growth.rds"),
  csv = here("data", "processed", "coral_growth.csv")
)

if (file.exists(cg_paths$rds)) {
  message("Loading coral_growth from RDS cache...")
  coral_growth <- readRDS(cg_paths$rds)
} else if (file.exists(cg_paths$csv)) {
  message("Loading coral_growth from CSV cache...")
  coral_growth <- readr::read_csv(cg_paths$csv, show_col_types = FALSE)
} else {
  message("No cached coral_growth found. Sourcing 6a.Coral.R (this may take a while).")
  # Optional flag you can check inside 6a to skip figure saving/printing
  options(coral.make_figs = FALSE)
  source(here("scripts", "MRB", "6a.Coral.R"), local = TRUE)
  stopifnot(exists("coral_growth"))
}

coral_growth <- coral_growth %>% mutate(coral_id = as.character(coral_id))

# ------------------------------------------------------------
# 3. Helper functions
# ------------------------------------------------------------
# Strip "FE-" prefix from coral IDs for joining with growth data
strip_fe <- function(x) stringr::str_remove(x, "^FE-")

# ------------------------------------------------------------
# 4. Load Master Physiological Data
# ------------------------------------------------------------
physio_df <- readr::read_csv(
  here("data", "MRB Amount", "1. amount_master_phys_data_v5.csv"),
  col_types = cols()
)

physio_meta <- readxl::read_excel(
  here("data", "MRB Amount", "README_amount_physio_metadata_v6.xlsx"),
  sheet = 1
)


# ------------------------------------------------------------
# 4. Inspect and Clean Physiological Data
# ------------------------------------------------------------
glimpse(physio_df)
physio_df <- physio_df %>%
  mutate(coral_id = strip_fe(as.character(coral_id)))

# ------------------------------------------------------------
# 5. Merge Physiology with Growth
# ------------------------------------------------------------
coral_physio_df <- physio_df %>%
  left_join(
    coral_growth %>% mutate(coral_id = as.character(coral_id)),
    by = "coral_id"
  )
glimpse(coral_physio_df)

# ------------------------------------------------------------
# 6. Select Key Physiology Metrics
# ------------------------------------------------------------
physio_metrics_df <- coral_physio_df %>%
  dplyr::select(
    coral_id,
    size_corrected_volume_growth,
    protein_mg_cm2,
    carb_mg_cm2,
    zoox_cells_cm2,
    afdw_mg_cm2
  )
glimpse(physio_metrics_df)
summary(physio_metrics_df %>% dplyr::select(-coral_id))

# ------------------------------------------------------------
# 7. Save Merged Data and Metrics
# ------------------------------------------------------------
write_csv(
  coral_physio_df,
  here("output", "figures_mrb", "physio", "merged_physio_growth.csv")
)
write_csv(
  physio_metrics_df,
  here("output", "figures_mrb", "physio", "physio_metrics.csv")
)

# ------------------------------------------------------------
# 8. Explore Covariance Among Physiology Metrics
# ------------------------------------------------------------
corr_df <- physio_metrics_df %>%
  dplyr::select(protein_mg_cm2, carb_mg_cm2, zoox_cells_cm2, afdw_mg_cm2)

p_corr <- ggpairs(corr_df)

ggsave(
  here("output", "figures_mrb", "physio", "physio_metric_correlations.png"),
  p_corr,
  width = 8, height = 8, dpi = 300,bg = "white"
)

# ------------------------------------------------------------
# 9. Regression Models: Physiology vs. Growth
# ------------------------------------------------------------
metrics <- c(
  "protein_mg_cm2", "carb_mg_cm2", "zoox_cells_cm2", "afdw_mg_cm2"
)
model_results <- map_dfr(metrics, function(m) {
  mod <- lm(
    formula(paste("size_corrected_volume_growth ~", m)),
    data = physio_metrics_df
  )
  tidy_mod   <- tidy(mod)   %>% filter(term != "(Intercept)")
  glance_mod <- glance(mod)
  tibble(
    metric    = m,
    estimate  = tidy_mod$estimate,
    std.error = tidy_mod$std.error,
    p.value   = tidy_mod$p.value,
    r.squared = glance_mod$r.squared
  )
})

write_csv(
  model_results,
  here("output", "figures_mrb", "physio", "physio_model_results.csv")
)

# ------------------------------------------------------------
# 10. Multiplot of Regression Relationships
# ------------------------------------------------------------
physio_long <- physio_metrics_df %>%
  pivot_longer(
    cols = -c(coral_id, size_corrected_volume_growth),
    names_to = "metric",
    values_to = "value"
  )

p_models <- ggplot(physio_long,
                   aes(x = value,
                       y = size_corrected_volume_growth)) +
  geom_point() +
  geom_smooth(method = "lm", se = FALSE) +
  facet_wrap(~ metric, scales = "free_x") +
  labs(
    x = "Physiology Metric",
    y = "Size-corrected Volume Growth"
  ) +
  theme_minimal()

ggsave(
  here("output", "figures_mrb", "physio", "physio_growth_regressions.png"),
  p_models,
  width = 10, height = 8, dpi = 300,bg = "white"
)


# ------------------------------------------------------------
# 11. PCA of Physiology Metrics: Coral Condition Score
# ------------------------------------------------------------
# Perform PCA on standardized physiology metrics
pca_res <- stats::prcomp(
  physio_metrics_df %>% dplyr::select(protein_mg_cm2, carb_mg_cm2, zoox_cells_cm2, afdw_mg_cm2),
  scale. = TRUE
)

# Scree plot data frame
var_exp <- pca_res$sdev^2 / sum(pca_res$sdev^2)
scree_df <- tibble::tibble(
  PC       = paste0("PC", seq_along(var_exp)),
  variance = var_exp
)

# Plot scree
p_scree <- ggplot2::ggplot(
  scree_df,
  ggplot2::aes(x = PC, y = variance)
) +
  ggplot2::geom_col() +
  ggplot2::geom_text(ggplot2::aes(label = round(variance, 2)), vjust = -0.5) +
  ggplot2::labs(
    title = "Scree Plot: Physiology PCA",
    x = "Principal Component",
    y = "Proportion Variance Explained"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(
  filename = here("output", "figures_mrb", "physio", "physio_pca_scree.png"),
  plot = p_scree,
  width = 6, height = 4, dpi = 300,
  bg = "white"
)

# Extract and save loadings for first two PCs
loadings_df <- as_tibble(pca_res$rotation, rownames = "metric") %>%
  dplyr::select(metric, PC1, PC2)
readr::write_csv(
  loadings_df,
  here("output", "figures_mrb", "physio", "physio_pca_loadings.csv")
)

# Plot loadings for PC1 and PC2
p_loadings <- loadings_df %>%
  tidyr::pivot_longer(cols = c(PC1, PC2), names_to = "PC", values_to = "loading") %>%
  ggplot2::ggplot(ggplot2::aes(x = metric, y = loading, fill = PC)) +
  ggplot2::geom_col(position = "dodge") +
  ggplot2::labs(
    title = "PCA Loadings for Physiology Metrics",
    x = "Metric",
    y = "Loading Value"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggplot2::ggsave(
  filename = here("output", "figures_mrb", "physio", "physio_pca_loadings.png"),
  plot = p_loadings,
  width = 8, height = 4, dpi = 300,
  bg = "white"
)

# Add inverted PC1 as coral condition metric
physio_metrics_df <- physio_metrics_df %>%
  dplyr::mutate(PC1 = -pca_res$x[, 1])

# Plot inverted PC1 vs. growth with intuitive axis
p_pc1 <- ggplot2::ggplot(
  physio_metrics_df,
  ggplot2::aes(x = PC1, y = size_corrected_volume_growth)
) +
  ggplot2::geom_point() +
  ggplot2::geom_smooth(method = "lm", se = FALSE) +
  ggplot2::labs(
    title = "PC1 (Coral Condition) vs. Size-corrected Volume Growth",
    x = "PC1: Coral Condition (Poor → Good)",
    y = "Size-corrected Volume Growth"
  ) +
  ggplot2::theme_minimal()

ggplot2::ggsave(
  filename = here("output", "figures_mrb", "physio", "physio_growth_pc1.png"),
  plot = p_pc1,
  width = 6, height = 4, dpi = 300,
  bg = "white"
)


#linear regression with PC1
pc1_model <- lm(
  size_corrected_volume_growth ~ PC1,
  data = physio_metrics_df
)

pc1_model_summary <- broom::tidy(pc1_model) %>%
  dplyr::filter(term != "(Intercept)") %>%
  dplyr::mutate(
    p.value = format.pval(p.value, digits = 2, scientific = TRUE),
    estimate = round(estimate, 3),
    std.error = round(std.error, 3)
  )




# 1. Response Y: select, log1p & z-score your physio metrics
Y_raw <- physio_metrics_df %>%
  dplyr::select(
    protein_mg_cm2,
    carb_mg_cm2,
    zoox_cells_cm2,
    afdw_mg_cm2
  )

# 2. Transform and scale
Y_scaled <- Y_raw %>%
  dplyr::mutate(across(everything(), log1p)) %>%
  scale() %>%
  as.data.frame()

# 3. Put coral_id back as row names
rownames(Y_scaled) <- physio_metrics_df$coral_id

# Inspect
head(Y_scaled)

# ------------------------------------------------------------
# Load CAFI community data
# ------------------------------------------------------------
MRBcafi_df <- readr::read_csv(
  here("data", "MRB Amount", "1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv"),
  show_col_types = FALSE
) %>%
  mutate(coral_id = strip_fe(as.character(coral_id)))

message("Loaded CAFI data: ", nrow(MRBcafi_df), " records from ",
        length(unique(MRBcafi_df$coral_id)), " corals")

# 2. Assemble community matrix X_raw (sites × species)
comm_abund <- MRBcafi_df %>%
  dplyr::group_by(coral_id, species) %>%
  dplyr::summarise(abundance = sum(count, na.rm = TRUE), .groups = "drop") %>%
  tidyr::pivot_wider(
    names_from  = species,
    values_from = abundance,
    values_fill = list(abundance = 0)
  )

# Filter out rows with NA coral_id before setting rownames
comm_abund <- comm_abund %>% filter(!is.na(coral_id))

# detach coral_id and set rownames
X_raw <- comm_abund %>% dplyr::select(-coral_id) %>% as.data.frame()
rownames(X_raw) <- comm_abund$coral_id

# 3. Align samples in Y_scaled and X_raw
common_ids <- intersect(rownames(Y_scaled), rownames(X_raw))
Y2 <- Y_scaled[common_ids, , drop = FALSE]
X2 <- X_raw  [common_ids, , drop = FALSE]

# Inspect dimensions
message("Y2 dims: ", paste(dim(Y2), collapse = " × "))
message("X2 dims: ", paste(dim(X2), collapse = " × "))

# 4. Hellinger-transform community (rows = sites, cols = species)
X2_hel <- vegan::decostand(X2, method = "hellinger")

# 5. Abundance‐based PCoA (Bray–Curtis on Hellinger data)
dist_abund <- vegan::vegdist(X2_hel, method = "bray")
pcoa_abund <- ape::pcoa(dist_abund)

# 6. Extract the first 5 PCoA axes
axes_abund <- as.data.frame(pcoa_abund$vectors[, 1:5])
colnames(axes_abund) <- paste0("PCoA_abund", 1:5)

# 7. (Optional) Check % variance explained
message(
  "Abundance-PCoA % var (axes 1–5): ",
  paste0(
    round(100 * pcoa_abund$values$Relative_eig[1:5], 1),
    collapse = ", "
  )
)

# Inspect
head(axes_abund)
dim(axes_abund)



# =============================================================================
# Section C: Ordination Analyses — RDA of Coral Physiology Constrained by CAFI Community
# =============================================================================

# --- 0. Load required packages ------------------------------------------------
library(dplyr)      # data wrangling
library(tibble)     # rowname handling
library(vegan)      # RDA, capscale, envfit
library(ape)        # PCoA
library(ggplot2)    # plotting
library(patchwork)  # multi‐panel layouts
library(gt)         # tables

# --- I. Data Preparation ----------------------------------------------------

# 1. Response matrix Y: physiology metrics
Y_raw <- physio_metrics_df %>%
  dplyr::select(
    protein_mg_cm2,
    carb_mg_cm2,
    zoox_cells_cm2,
    afdw_mg_cm2
  )

Y_scaled <- Y_raw %>%
  dplyr::mutate(dplyr::across(everything(), log1p)) %>%
  scale() %>% as.data.frame()

rownames(Y_scaled) <- physio_metrics_df$coral_id

# 2. Predictor matrix X: Hellinger‐transformed species abundances
# Create Hellinger-transformed community matrix
comm_matrix_for_hel <- comm_abund %>%
  dplyr::select(-coral_id) %>%
  as.data.frame()
rownames(comm_matrix_for_hel) <- comm_abund$coral_id

comm_hel <- vegan::decostand(comm_matrix_for_hel, method = "hellinger")
community_hellinger <- comm_hel

# 3. Align samples
common_ids <- intersect(rownames(Y_scaled), rownames(community_hellinger))
Y_matched <- Y_scaled[common_ids, , drop = FALSE]
X_matched <- community_hellinger[common_ids, , drop = FALSE]
stopifnot(identical(rownames(Y_matched), rownames(X_matched)))

# --- II. Full RDA: Physiology ~ All Species ----------------------------------

rda_all <- vegan::rda(
  as.matrix(Y_matched) ~ .,
  data = as.data.frame(X_matched)
)

anova_all_overall <- vegan::anova.cca(rda_all, permutations = 999)
anova_all_terms   <- vegan::anova.cca(rda_all, by = "terms", permutations = 999)
anova_all_axes    <- vegan::anova.cca(rda_all, by = "axis",  permutations = 999)
r2_all_adj        <- vegan::RsquareAdj(rda_all)$adj.r.squared

cat("\n--- Full RDA: Physiology ~ All species ---\n")
print(anova_all_overall)
print(anova_all_terms)
print(anova_all_axes)
cat("Adjusted R² =", round(r2_all_adj, 3), "\n")

# --- III. Alternative RDA: Physiology ~ First 5 PCoA Axes --------------------

# 1. Bray–Curtis PCoA on Hellinger data
bray_dist <- vegan::vegdist(X_matched, method = "bray")
pcoa_res  <- ape::pcoa(bray_dist)

# 2. Extract first 5 axes
pcoa_scores <- as.data.frame(pcoa_res$vectors[, 1:5, drop = FALSE])
colnames(pcoa_scores) <- paste0("PCoA", 1:5)
pcoa_scores <- pcoa_scores[common_ids, , drop = FALSE]

# 3. RDA on those axes
rda_pcoa5 <- vegan::rda(
  as.matrix(Y_matched) ~ .,
  data = as.data.frame(pcoa_scores)
)

anova_p5_overall <- vegan::anova.cca(rda_pcoa5,               permutations = 999)
anova_p5_terms   <- vegan::anova.cca(rda_pcoa5, by = "terms",  permutations = 999)
anova_p5_axes    <- vegan::anova.cca(rda_pcoa5, by = "axis",   permutations = 999)
r2_p5_adj        <- vegan::RsquareAdj(rda_pcoa5)$adj.r.squared

cat("\n--- PCoA₁–₅ RDA: Physiology ~ PCoA axes ---\n")
print(anova_p5_overall)
print(anova_p5_terms)
print(anova_p5_axes)
cat("Adjusted R² =", round(r2_p5_adj, 3), "\n")

# --- IV. Publication‐Quality Multipanel Figure ------------------------------

# A) Scatter of PCoA1 vs constrained RDA1
site_scores <- tibble::tibble(
  coral_id = common_ids,
  PCoA1    = pcoa_scores[, "PCoA1"],
  RDA1     = vegan::scores(rda_pcoa5, display = "sites", choices = 1)[,1]
)

p_scatter <- ggplot2::ggplot(site_scores, ggplot2::aes(PCoA1, RDA1)) +
  ggplot2::geom_point(alpha = 0.7, size = 2) +
  ggplot2::geom_smooth(method = "lm", se = TRUE, color = "#0072B2") +
  ggplot2::labs(
    title = "PCoA₁ vs RDA₁ (Physiology ~ PCoA₁–₅)",
    x     = "PCoA Axis 1",
    y     = "RDA Axis 1"
  ) +
  ggplot2::theme_minimal(base_size = 14)

# B) Physiology trait loadings onto RDA1 (full species model)
trait_load <- vegan::scores(rda_all, display = "species", choices = 1) %>%
  as.data.frame() %>%
  tibble::rownames_to_column("trait") %>%
  dplyr::rename(loading = RDA1) %>%
  dplyr::arrange(dplyr::desc(loading))

p_traits <- ggplot2::ggplot(trait_load, ggplot2::aes(
  x = reorder(trait, loading), y = loading
)) +
  ggplot2::geom_col(fill = "#3182BD") +
  ggplot2::coord_flip() +
  ggplot2::labs(
    title = "Physiology Trait Loadings on RDA₁",
    x     = NULL, y = "Loading"
  ) +
  ggplot2::theme_minimal(base_size = 14)

# C) Species envfit loadings on PCoA1
pcoa_cap <- vegan::capscale(X_matched ~ 1, distance = "bray")
envfit_sp <- vegan::envfit(
  ord = pcoa_cap,
  env = X_matched,
  perm = 999
)
sp_load <- as.data.frame(envfit_sp$vectors$arrows)[, "MDS1", drop = FALSE] %>%
  tibble::rownames_to_column("species") %>%
  dplyr::rename(loading = MDS1) %>%
  dplyr::arrange(dplyr::desc(abs(loading)))

top_species <- dplyr::bind_rows(
  dplyr::slice_max(sp_load, loading, n = 10),
  dplyr::slice_min(sp_load, loading, n = 10)
)

p_species <- ggplot2::ggplot(top_species, ggplot2::aes(
  x = reorder(species, loading), y = loading, fill = loading > 0
)) +
  ggplot2::geom_col(show.legend = FALSE) +
  ggplot2::coord_flip() +
  ggplot2::scale_fill_manual(values = c("TRUE"="#2CA25F","FALSE"="#DE2D26")) +
  ggplot2::labs(
    title = "Species Envfit Loadings on PCoA₁",
    x     = NULL, y = "Loading"
  ) +
  ggplot2::theme_minimal(base_size = 14)

# Combine panels
combined_plot <- (p_scatter | p_traits) / p_species +
  patchwork::plot_annotation(
    title = "Community ⇄ Physiology: Ordination Summaries",
    theme = ggplot2::theme(plot.title = ggplot2::element_text(
      size=16, face="bold", hjust = 0.5
    ))
  )

print(combined_plot)
ggplot2::ggsave(
  "output/mrb/figures/physio/ordination_summary.png", combined_plot,
  width = 12, height = 10, dpi = 300
)

# -----------------------------------------------------------------------------
# V. Summary Table of PCoA₁–₅ → RDA: Coral Physiology
# -----------------------------------------------------------------------------

# Load required packages
library(dplyr)
library(tibble)
library(gt)

# Helper to tidy anova.cca outputs, always returning `Adj. R²` as character
make_anova_df <- function(tbl, stage, include_model = FALSE) {
  df <- as.data.frame(tbl) %>%
    tibble::rownames_to_column("Predictor")
  
  # drop the 'Residual' row if it's not the overall model
  if (!include_model) {
    df <- df %>% dplyr::filter(Predictor != "Residual")
  }
  
  df %>%
    dplyr::transmute(
      Test             = stage,
      Predictor        = Predictor,
      df               = Df,
      `Explained Var.` = round(Variance, 3),
      `F-value`        = round(F,        2),
      `p-value`        = ifelse(
        `Pr(>F)` < 0.001,
        "<0.001",
        sprintf("%.3f", `Pr(>F)`)
      ),
      `Adj. R²`        = if (include_model) sprintf("%.3f", r2_p5_adj) else ""
    )
}

# 1) Build each piece
tab_overall <- make_anova_df(anova_p5_overall, "Overall model", include_model = TRUE)
tab_terms   <- make_anova_df(anova_p5_terms,   "Term tests")
tab_axes    <- make_anova_df(anova_p5_axes,    "Axis tests")

# 2) Stack them into one data.frame
summary_tbl <- dplyr::bind_rows(tab_overall, tab_terms, tab_axes)

# 3) Render a publication‐quality GT table
summary_tbl %>%
  gt() %>%
  cols_align(
    align   = "center",
    columns = everything()
  ) %>%
  cols_label(
    Test             = "Test",
    Predictor        = "Predictor",
    df               = "df",
    `Explained Var.` = "Explained Var.",
    `F-value`        = "F-value",
    `p-value`        = "p-value",
    `Adj. R²`        = "Adj. R²"
  ) %>%
  tab_header(
    title    = md("**PCoA₁–₅ → RDA: Coral Physiology**"),
    subtitle = "Permutation tests (999) & Adjusted R²"
  ) %>%
  tab_source_note(
    source_note = md("Overall = omnibus; Term tests = sequential; Axis tests = forward selection.")
  )




# =============================================================================
# [I] SPECIES REGRESSIONS: raw abundance ~ all physio metrics
# =============================================================================



message("---- [I2] SPECIES REGRESSIONS: raw abundance ~ all physio metrics ----")


# 1. Which coral_ids have both community data and physiology data?
common_ids <- intersect(comm_abund$coral_id, physio_metrics_df$coral_id)

# 2. Build master df: raw counts + physio metrics (including PC1)
df_all <- comm_abund %>%
  dplyr::filter(coral_id %in% common_ids) %>%
  # explicitly call dplyr::select here to avoid masking
  dplyr::left_join(
    dplyr::select(
      physio_metrics_df,
      coral_id,
      PC1,
      protein_mg_cm2,
      carb_mg_cm2,
      zoox_cells_cm2,
      afdw_mg_cm2
    ),
    by = "coral_id"
  )

# 3. Identify species & metrics
species_cols <- setdiff(
  names(df_all),
  c("coral_id", "PC1",
    "protein_mg_cm2", "carb_mg_cm2",
    "zoox_cells_cm2", "afdw_mg_cm2")
)
metrics <- c("PC1",
             "protein_mg_cm2",
             "carb_mg_cm2",
             "zoox_cells_cm2",
             "afdw_mg_cm2")

# 4. Fit one lm(abundance ~ predictor) **presence-only** for each combo
species_models2 <- purrr::map_dfr(species_cols, function(sp) {
  purrr::map_dfr(metrics, function(met) {
    dfp <- df_all %>%
      dplyr::select(
        abundance = all_of(sp),
        predictor = all_of(met)
      ) %>%
      # presence-only and non-NA predictor
      dplyr::filter(abundance > 0, !is.na(predictor))
    
    n <- nrow(dfp)
    if (n < 3) {
      return(tibble::tibble(
        species   = sp,
        metric    = met,
        slope     = NA_real_,
        p.value   = NA_real_,
        r.squared = NA_real_,
        n         = n
      ))
    }
    
    mod <- lm(abundance ~ predictor, data = dfp)
    td  <- broom::tidy(mod) %>% dplyr::filter(term == "predictor")
    gl  <- broom::glance(mod)
    
    tibble::tibble(
      species   = sp,
      metric    = met,
      slope     = td$estimate,
      p.value   = td$p.value,
      r.squared = gl$r.squared,
      n         = n
    )
  })
})

# 5. Inspect and save
print(species_models2)
readr::write_csv(
  species_models2,
  here("output","MRB","figures","physio","species_physio_regression_table.csv")
)


# =============================================================================
# [E] FORWARD SELECTION OF PCoA AXES
# =============================================================================
# NOTE: This section is commented out because it references undefined variables
# (axes_inc, rda_abund, rda_inc). These need to be created first.
# message("---- [E] FORWARD SELECTION ----")
#
# # 1) Null models
# base_abund <- vegan::rda(Y2 ~ 1, data = axes_abund)
# base_inc   <- vegan::rda(Y2 ~ 1, data = axes_inc)
#
# # 2) Forward‐step selection
# fwd_abund <- vegan::ordistep(
#   base_abund,
#   scope       = formula(rda_abund),
#   direction   = "forward",
#   permutations = 999,
#   trace       = FALSE
# )
# sel_abund_axes <- all.vars(fwd_abund$call$formula[[3]])
# message("Selected abundance‐PCoA axes: ", paste(sel_abund_axes, collapse = ", "))
#
# fwd_inc <- vegan::ordistep(
#   base_inc,
#   scope       = formula(rda_inc),
#   direction   = "forward",
#   permutations = 999,
#   trace       = FALSE
# )
# sel_inc_axes <- all.vars(fwd_inc$call$formula[[3]])
# message("Selected incidence‐PCoA axes: ", paste(sel_inc_axes, collapse = ", "))


# =============================================================================
# [F] BIPLOTS OF THE SELECTED RDAs
# =============================================================================
# NOTE: This section is commented out because it depends on section E which is also commented out
#
# make_biplot_df <- function(rda_obj) {
#   sites  <- vegan::scores(rda_obj, display = "sites", scaling = 2) %>% as.data.frame()
#   arrows <- vegan::scores(rda_obj, display = "bp",    scaling = 2) %>% as.data.frame()
#   colnames(sites)[1:2]  <- c("RDA1", "RDA2")
#   colnames(arrows)[1:2] <- c("RDA1", "RDA2")
#   list(
#     sites  = tibble::rownames_to_column(sites,  "coral_id"),
#     arrows = tibble::rownames_to_column(arrows, "variable")
#   )
# }
#
# # 1) Re-fit RDAs using only the selected axes
# rda_abund_sel <- vegan::rda(
#   Y2 ~ .,
#   data = axes_abund[, sel_abund_axes, drop = FALSE]
# )
# rda_inc_sel <- vegan::rda(
#   Y2 ~ .,
#   data = axes_inc[, sel_inc_axes, drop = FALSE]
# )
#
# # 2) Build biplot dataframes
# bpdf_abund_sel <- make_biplot_df(rda_abund_sel)
# bpdf_inc_sel   <- make_biplot_df(rda_inc_sel)
#
# # 3) Plotting function
# plot_rda <- function(bpdf, title) {
#   ggplot() +
#     geom_point(data = bpdf$sites, aes(RDA1, RDA2), color = "grey50", size = 2) +
#     geom_segment(data = bpdf$arrows,
#                  aes(x = 0, y = 0, xend = RDA1, yend = RDA2),
#                  arrow = grid::arrow(length = grid::unit(0.2, "cm")),
#                  color = "#0072B2") +
#     geom_text_repel(data = bpdf$arrows,
#                     aes(RDA1, RDA2, label = variable),
#                     color = "#0072B2", size = 3, fontface = "italic") +
#     labs(title = title, x = "RDA1", y = "RDA2") +
#     theme_bw(base_size = 12) +
#     theme(panel.grid = element_blank())
# }
#
# # 4) Draw side‐by‐side
# g_abund_sel <- plot_rda(bpdf_abund_sel, "Abundance PCoA → RDA (Selected Axes)")
# g_inc_sel   <- plot_rda(bpdf_inc_sel,   "Incidence PCoA → RDA (Selected Axes)")
#
# print(g_abund_sel + g_inc_sel + patchwork::plot_layout(ncol = 2))
#
# # 5) Save figure
# ggplot2::ggsave(
#   filename = file.path(fig_dir, "RDA_biplots_selected_axes.png"),
#   plot     = g_abund_sel + g_inc_sel + patchwork::plot_layout(ncol = 2),
#   width    = 12,
#   height   = 6
# )



# =============================================================================
# [J] PDF of Species regressions w/ presence-only points (zeroes removed)
#     Using raw abundance (counts) instead of Hellinger
# =============================================================================

# ensure output dir exists
# dir.create(here::here("output","MRB","figures","physio"),
#            recursive = TRUE, showWarnings = FALSE)

# assemble master data.frame using raw counts from X_raw
# 3. Assemble master df: raw counts + PC1 + key metrics
df_all <- comm_abund %>%
  dplyr::filter(coral_id %in% common_ids) %>%
  dplyr::left_join(
    physio_metrics_df %>%
      dplyr::select(coral_id, PC1, protein_mg_cm2, carb_mg_cm2, zoox_cells_cm2),
    by = "coral_id"
  )
# identify valid species (non-zero variance & at least 3 non-NAs)
species_cols <- setdiff(
  colnames(df_all),
  c("coral_id","size_corrected_volume_growth",
    "protein_mg_cm2","carb_mg_cm2",
    "zoox_cells_cm2","afdw_mg_cm2","PC1")
)
valid_sp <- species_cols[sapply(df_all[species_cols], function(x) {
  sum(!is.na(x)) > 2 && sd(x, na.rm = TRUE) > 0
})]

# open PDF device
pdf(here::here("output","MRB","figures","physio","species_physio_panels.pdf"),
    width = 8, height = 8)

for (sp in valid_sp) {
  # select raw abundance and coral metrics, drop zeros
  dfp <- df_all %>%
    dplyr::select(
      coral_id,
      abundance     = !!rlang::sym(sp),
      PC1,
      carb_mg_cm2,
      zoox_cells_cm2,
      protein_mg_cm2
    ) %>%
    dplyr::filter(abundance > 0)
  
  # helper to fit & annotate a single panel
  make_plot <- function(var, ylab, title) {
    # fit model: metric ~ abundance
    formula <- stats::as.formula(paste0(var, " ~ abundance"))
    mod     <- stats::lm(formula, data = dfp)
    stats   <- broom::glance(mod)
    x_max   <- max(dfp$abundance,          na.rm = TRUE)
    y_max   <- max(dfp[[var]],             na.rm = TRUE)
    label   <- sprintf("R² = %.2f\np = %.3f", stats$r.squared, stats$p.value)
    
    ggplot2::ggplot(dfp, aes(x = abundance, y = .data[[var]])) +
      ggplot2::geom_point(alpha = 0.6) +
      ggplot2::geom_smooth(method = "lm", se = TRUE) +
      ggplot2::annotate("text",
                        x = x_max, y = y_max,
                        label = label,
                        hjust = 1, vjust = 1,
                        size = 3) +
      ggplot2::labs(title = title,
                    x = "Abundance (count)",
                    y = ylab) +
      ggplot2::theme_minimal(base_size = 12)
  }
  
  # build the four panels
  p1 <- make_plot("PC1",            "Coral Condition PC1",     paste(sp, "vs PC1"))
  p2 <- make_plot("carb_mg_cm2",    "Carb (mg/cm²)",           paste(sp, "vs Carbs"))
  p3 <- make_plot("zoox_cells_cm2", "Zoox cells/cm²",          paste(sp, "vs Zoox"))
  p4 <- make_plot("protein_mg_cm2","Protein (mg/cm²)",         paste(sp, "vs Protein"))
  
  # combine into a 2×2 grid and print
  print(
    (p1 | p2) /
      (p3 | p4) +
      patchwork::plot_annotation(
        title = sp,
        theme = ggplot2::theme(plot.title = element_text(face="bold"))
      )
  )
}

# close PDF
dev.off()

# =============================================================================
# [I2] SPECIES REGRESSIONS: raw abundance ~ all physio metrics
# =============================================================================  

# prepare df and flag significance
df2 <- species_models2 %>%
  filter(!is.na(slope)) %>%
  mutate(
    signif = p.value < 0.05,
    abs_slope = abs(slope)
  )

# pick top 3 absolute slopes among significant for each metric
label_df <- df2 %>%
  filter(signif) %>%
  group_by(metric) %>%
  slice_max(abs_slope, n = 3, with_ties = FALSE)

# Volcano plot w/ labels
p_volcano_lbl <- ggplot(df2, aes(
  x = slope,
  y = -log10(p.value),
  color = signif,
  size  = n
)) +
  geom_point(alpha = 0.7) +
  geom_text_repel(
    data = label_df,
    aes(label = species),
    size = 3,
    max.overlaps = 10
  ) +
  scale_color_manual(
    values = c("FALSE" = "grey60", "TRUE" = "firebrick"),
    labels = c("p ≥ 0.05", "p < 0.05"),
    name   = ""
  ) +
  facet_wrap(~ metric, scales = "free") +
  labs(
    title = "Volcano: Species Abundance ~ Physiology",
    x     = "Slope (effect size)",
    y     = "-log10(p-value)",
    size  = "n (non-zero pts)"
  ) +
  theme_minimal(base_size = 13)

print(p_volcano_lbl)


# Effect‐size vs. R² plot w/ the same labels
p_eff_r2_lbl <- ggplot(df2, aes(
  x = slope,
  y = r.squared,
  color = signif,
  size  = n
)) +
  geom_point(alpha = 0.7) +
  geom_text_repel(
    data = label_df,
    aes(label = species),
    size = 3,
    max.overlaps = 10
  ) +
  scale_color_manual(
    values = c("FALSE" = "grey60", "TRUE" = "firebrick"),
    labels = c("p ≥ 0.05", "p < 0.05"),
    name   = ""
  ) +
  facet_wrap(~ metric, scales = "free") +
  labs(
    title = "Effect size vs. R²: Species Abundance ~ Physiology",
    x     = "Slope (effect size)",
    y     = expression(R^2),
    size  = "n (non-zero pts)"
  ) +
  theme_minimal(base_size = 13)

print(p_eff_r2_lbl)


# NOTE: This section is commented out because it references undefined variable 'res_df'
# You may want to use 'species_models2' instead if you want significant species plots
#
# # 1) keep only the significant ones
# sig_df <- res_df %>%
#   filter(!is.na(p.value), p.value < 0.05)
#
# # 1) keep only the significant ones, and drop the dummy "NA" species
# sig_df <- res_df %>%
#   filter(
#     !is.na(p.value),
#     p.value < 0.05,
#     species != "NA"
#   )
# # 2) open a PDF
# pdf(here("output","MRB","figures","physio","signif_species_regs.pdf"),
#     width = 6, height = 4)
#
# # 3) loop through each significant model
# for(i in seq_len(nrow(sig_df))) {
#   sp   <- sig_df$species[i]
#   met  <- sig_df$metric[i]
#   slp  <- signif(sig_df$slope[i],  3)
#   pval <- signif(sig_df$p.value[i], 3)
#
#   # join raw counts → one physio metric, rename that physio column to "physio"
#   dfp <- comm_abund %>%
#     filter(coral_id %in% physio_metrics_df$coral_id) %>%
#     mutate(coral_id = as.character(coral_id)) %>%
#     left_join(
#       physio_metrics_df %>%
#         mutate(coral_id = as.character(coral_id)) %>%
#         # rename the metric column to "physio" for plotting
#         dplyr::select(coral_id, physio = all_of(met)),
#       by = "coral_id"
#     ) %>%
#     # now pull only coral_id, abundance, physio
#     dplyr::select(
#       coral_id,
#       abundance = all_of(sp),
#       physio
#     ) %>%
#     filter(abundance > 0, !is.na(physio))
#
#   # build the scatter + lm with annotation
#   p <- ggplot(dfp, aes(x = physio, y = abundance)) +
#     geom_point(alpha = 0.6) +
#     geom_smooth(method = "lm", se = FALSE) +
#     labs(
#       title    = paste0(sp, " vs ", met),
#       subtitle = paste0("slope = ", slp, ", p = ", pval),
#       x        = met,
#       y        = "Abundance (count)"
#     ) +
#     theme_minimal(base_size = 13)
#
#   print(p)
# }
#
# # 4) close the PDF
# dev.off()

message("\n=== Script complete! ===")
message("Commented sections (E, F, and final res_df section) can be uncommented once the required variables are defined.")