# ============================================================================
# TITLE: Coral Colony Growth + Physiology Analyses (2019–2021) with Reef RE
# NOTE: All plots are printed *and* saved.
# ============================================================================

# ---- 1. Setup ----------------------------------------------------------------
set.seed(42)

suppressPackageStartupMessages({
  library(tidyverse)
  library(stringr)
  library(readr)
  library(readxl)
  library(here)
  library(lme4)
  library(lmerTest)
  library(car)
  library(broom)
  library(broom.mixed)
  library(scales)
  library(cli)
  library(GGally)
  library(patchwork)
  library(forcats)
  library(tibble)
  library(purrr)
})

# ---- 1.1 Helpers -------------------------------------------------------------
cols_trt <- c("1" = "#66C2A5", "3" = "#8DA0CB", "6" = "#FFD92F")

# Publication theme ------------------------------------------------------------
theme_pub <- function(base_size = 11, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      panel.border      = element_rect(colour = "black", linewidth = 0.6, fill = NA),
      axis.ticks.length = unit(2.5, "mm"),
      axis.text         = element_text(colour = "black"),
      legend.position   = "top",
      legend.title      = element_text(face = "bold"),
      legend.key.width  = unit(6, "mm"),
      legend.key.height = unit(4, "mm"),
      strip.background  = element_rect(fill = "grey92", colour = "black", linewidth = 0.5),
      strip.text        = element_text(face = "bold"),
      plot.title        = element_text(face = "bold", hjust = 0, margin = margin(b = 6)),
      plot.subtitle     = element_text(hjust = 0, margin = margin(b = 6)),
      plot.caption      = element_text(size = rel(0.8), hjust = 1),
      plot.margin       = margin(7, 7, 7, 7)
    )
}

# Default geom tweaks
update_geom_defaults("violin",   list(linewidth = 0.4))
update_geom_defaults("boxplot",  list(linewidth = 0.5))
update_geom_defaults("point",    list(size = 2))
update_geom_defaults("line",     list(linewidth = 0.8))

# Replace your existing helpers with these:

# --- Drop-in replacement for your savers (paste once) ------------------------
save_both <- function(plot, file_stub, w = 8, h = 6, dpi = 600, bg = "white") {
  # PNG always
  ggplot2::ggsave(paste0(file_stub, ".png"),
                  plot, width = w, height = h, dpi = dpi, bg = bg, units = "in")
  # PDF: use cairo if available, otherwise base pdf — and don't crash if neither
  dev_name <- if (isTRUE(capabilities("cairo"))) "cairo_pdf" else "pdf"
  try(
    ggplot2::ggsave(paste0(file_stub, ".pdf"),
                    plot, width = w, height = h, device = dev_name, bg = bg, units = "in"),
    silent = TRUE
  )
}

show_and_save <- function(plot, file, w = 8, h = 6, dpi = 600, bg = "white") {
  print(plot)
  file_stub <- tools::file_path_sans_ext(file)
  save_both(plot, file_stub, w, h, dpi, bg)
}

show_and_save <- function(plot, file, w = 8, h = 6, dpi = 600, bg = "white") {
  print(plot)
  file_stub <- tools::file_path_sans_ext(file)
  save_both(plot, file_stub, w, h, dpi, bg)
}
save_plot <- show_and_save

strip_fe     <- function(x) str_remove(x, "^FE-")
alive_thresh <- 0.80

# Output dirs
out_dir_fig  <- here("output", "figures_mrb", "coral")
out_dir_phys <- file.path(out_dir_fig, "physio")
dir.create(out_dir_fig,  recursive = TRUE, showWarnings = FALSE)
dir.create(out_dir_phys, recursive = TRUE, showWarnings = FALSE)

# ---- 2. Load Raw Data --------------------------------------------------------
cli::cli_h2("Loading raw mesh, treatment, & manual % alive data")

data_2019 <- read_csv(here("data/MRB Amount/MRB_2019_200K_mesh_measure.csv"),
                      show_col_types = FALSE)
data_2021 <- read_csv(here("data/MRB Amount/MRB_May_2021_200K_mesh_measure.csv"),
                      show_col_types = FALSE)

treatment_df_raw <- read_csv(here("data/MRB Amount/coral_id_position_treatment.csv"),
                             show_col_types = FALSE)

manual_file <- here("data", "MRB Amount",
                    "1. amount_manual_colony_measurements_dec2019_and_may2021.xlsx")

manual_alive <- read_excel(manual_file) %>%
  mutate(
    coral_id      = strip_fe(as.character(coral_id)),
    percent_alive = percent_alive_may21 / 100
  ) %>%
  dplyr::select(coral_id, percent_alive)

# ---- 3. Clean Treatment / Reef Lookup ---------------------------------------
cli::cli_h2("Building treatment & reef lookup")

treatment_df <- treatment_df_raw %>%
  mutate(
    coral_id  = strip_fe(as.character(coral_id)),
    treatment = as.factor(treatment),
    row_num   = str_extract(position, "^\\d+"),
    col_num   = str_extract(position, "(?<=-)\\d+"),
    reef      = paste0("Reef_", row_num, "-", col_num)
  ) %>%
  dplyr::select(coral_id, treatment, reef) %>%
  distinct()

stopifnot(all(c("coral_id","treatment","reef") %in% names(treatment_df)))

# ---- 4. Process 2019 Mesh Data ----------------------------------------------
cli::cli_h2("Processing 2019 mesh data")

data_2019 <- data_2019 %>%
  mutate(
    reef            = str_extract(Chunk, "^\\d+-\\w*"),
    project_code    = str_extract(Chunk, "\\(([^)]+)\\)") %>% str_remove_all("[()]"),
    coral_id        = str_extract(Chunk, "POC\\d+") %>% strip_fe(),
    coral_replicate = str_extract(reef, "[A-Z]$") %>% replace_na("A"),
    open_closed     = str_extract(Model, "_(open|closed)_") %>% str_replace_all("_", "")
  ) %>%
  rename_with(str_trim)

data_2019 <- data_2019 %>%
  group_by(coral_id, open_closed) %>%
  mutate(version_count = n_distinct(Version)) %>%
  ungroup() %>%
  filter(!(Version == 1 & version_count > 1)) %>%
  dplyr::select(-version_count)

data_2019 <- data_2019 %>%
  mutate(
    reef_number = str_extract(reef, "^\\d+-\\d+"),
    reef_letter = str_remove(reef, "^\\d+-\\d") %>% replace_na("A")
  )

open_19 <- data_2019 %>%
  filter(open_closed == "open") %>%
  dplyr::select(coral_id, surface_area_open = `Surface Area (cm^2)`)

closed_19 <- data_2019 %>% filter(open_closed == "closed")

coral_2019 <- closed_19 %>%
  left_join(open_19, by = "coral_id") %>%
  mutate(`Surface Area (cm^2)` = surface_area_open) %>%
  dplyr::select(-surface_area_open)

# ---- 5. Process 2021 Mesh Data ----------------------------------------------
cli::cli_h2("Processing 2021 mesh data")

data_2021 <- data_2021 %>%
  mutate(
    reef            = str_extract(Chunk, "^\\d+-\\w*"),
    project_code    = str_extract(Chunk, "\\(([^)]+)\\)") %>% str_remove_all("[()]"),
    coral_id        = str_extract(Chunk, "POC\\d+") %>% strip_fe(),
    coral_replicate = str_extract(reef, "[A-Z]$") %>% replace_na("A"),
    open_closed     = str_extract(Model, "_(open|closed)_") %>% str_replace_all("_", "")
  ) %>%
  distinct() %>%
  mutate(
    reef_number = str_extract(reef, "^\\d+-\\d+"),
    reef_letter = str_remove(reef, "^\\d+-\\d") %>% replace_na("A")
  )

open_21 <- data_2021 %>%
  filter(open_closed == "open") %>%
  dplyr::select(coral_id, surface_area_open = `Surface Area (cm^2)`)

open_21u <- open_21 %>%
  group_by(coral_id) %>%
  summarise(surface_area_open = mean(surface_area_open, na.rm = TRUE), .groups = "drop")

closed_21 <- data_2021 %>% filter(open_closed == "closed")

coral_2021 <- closed_21 %>%
  left_join(open_21u, by = "coral_id") %>%
  mutate(`Surface Area (cm^2)` = surface_area_open) %>%
  dplyr::select(-surface_area_open)

# ---- 6. Combine Years & Derive Metrics --------------------------------------
cli::cli_h2("Combining years & computing growth metrics")

coral_2019 <- coral_2019 %>% mutate(dataset_year = "2019") %>%
  dplyr::select(-Version, -Issues_with_model)
coral_2021 <- coral_2021 %>% mutate(dataset_year = "2021")

common_cols <- intersect(names(coral_2019), names(coral_2021))
coral_2019  <- coral_2019 %>% dplyr::select(dplyr::all_of(common_cols), dataset_year)
coral_2021  <- coral_2021 %>% dplyr::select(dplyr::all_of(common_cols), dataset_year)

coral_all <- bind_rows(coral_2019, coral_2021)

names(coral_all) <- c(
  "chunk","model","model_type","surface_area_cm2","area_cm2","max_height_cm",
  "min_height_cm","height_range_cm","volume_cm3","extent_volume_cm3",
  "convex_hull_volume_cm3","reef","project_code","coral_id","coral_replicate",
  "open_closed","reef_number","reef_letter","dataset_year"
)

coral_all <- coral_all %>%
  mutate(interstitial_space_cm3 = convex_hull_volume_cm3 - volume_cm3)

coral_wide <- coral_all %>%
  dplyr::select(coral_id, dataset_year,
                surface_area_cm2, volume_cm3, max_height_cm, interstitial_space_cm3) %>%
  pivot_wider(names_from = dataset_year,
              values_from = c(surface_area_cm2, volume_cm3, max_height_cm, interstitial_space_cm3),
              names_glue = "{.value}_{dataset_year}")

coral_changes <- coral_wide %>%
  mutate(
    delta_surface_area  = surface_area_cm2_2021          - surface_area_cm2_2019,
    delta_volume        = volume_cm3_2021                - volume_cm3_2019,
    delta_max_height    = max_height_cm_2021             - max_height_cm_2019,
    delta_interstitial  = interstitial_space_cm3_2021    - interstitial_space_cm3_2019
  )

# ---- 7. Attach Treatment/Reef & % Alive; Filter -----------------------------
cli::cli_h2("Joining treatment/reef/% alive & filtering colonies")

vol_df <- coral_wide %>%
  dplyr::select(coral_id, volume_cm3_2019, volume_cm3_2021) %>%
  rename(vol_2019 = volume_cm3_2019,
         vol_2021 = volume_cm3_2021)

meta_df <- treatment_df %>%
  left_join(manual_alive, by = "coral_id")

coral_treatment <- coral_changes %>%
  left_join(meta_df, by = "coral_id") %>%
  left_join(vol_df,  by = "coral_id") %>%
  mutate(
    treatment     = droplevels(treatment),
    percent_alive = coalesce(percent_alive, 0)
  )

missing_tr <- coral_treatment %>% filter(is.na(treatment) | is.na(reef))
if (nrow(missing_tr) > 0) cli::cli_alert_warning("{nrow(missing_tr)} rows missing treatment/reef info.")

# --- 7A. Visualize % alive & justify threshold -------------------------------
cli::cli_h2("Visualizing percent alive to justify 80% cutoff")

p_alive_hist <- ggplot(coral_treatment, aes(percent_alive)) +
  geom_histogram(binwidth = 0.05, fill = "#3182BD", color = "white") +
  geom_vline(xintercept = alive_thresh, linetype = "dashed", size = 1) +
  scale_x_continuous(labels = percent_format(accuracy = 1)) +
  labs(title = "% Alive distribution (May 2021)",
       x = "Proportion alive", y = "Count") +
  theme_pub(base_size = 13)

show_and_save(p_alive_hist, file.path(out_dir_fig, "percent_alive_hist.png"), w = 6, h = 4)

meta_trt <- meta_df %>%
  mutate(percent_alive_scaled = percent_alive,
         treatment = droplevels(treatment))

cli::cli_h2("meta_trt (percent_alive + treatment) -- full print")
print(meta_trt %>% arrange(coral_id), n = Inf)

p_alive_trt <- meta_trt %>%
  ggplot(aes(x = treatment, y = percent_alive_scaled, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA) +
  geom_jitter(width = 0.15, alpha = 0.6, size = 1.8, colour = "gray30") +
  geom_hline(yintercept = alive_thresh, linetype = 2) +
  scale_y_continuous(labels = percent_format()) +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(title = "Percent Alive by Treatment (dashed = 80% cutoff)",
       x = "Treatment", y = "Percent Alive") +
  theme_pub(base_size = 13)

show_and_save(p_alive_trt,
              file.path(out_dir_fig, "percent_alive_by_treatment.png"),
              w = 7, h = 5)

keep_ids <- coral_treatment %>%
  filter(percent_alive >= alive_thresh) %>%
  pull(coral_id)

cli::cli_alert_info("{length(keep_ids)} colonies retained (>= {alive_thresh*100}% alive).")

coral_treatment_f <- coral_treatment %>% filter(coral_id %in% keep_ids)

# ============================================================================
# 8. Growth Analyses (Random Reef Effects)  [Filtered] ------------------------
# ============================================================================
cli::cli_h2("Section 8: Volume ANCOVA & size-corrected growth (filtered)")

ancova_dat <- coral_treatment_f %>%
  dplyr::select(coral_id, reef, treatment, vol_2019, vol_2021) %>%
  drop_na(vol_2019, vol_2021, treatment, reef) %>%
  mutate(
    log_init  = log(vol_2019),
    log_final = log(vol_2021)
  )

m_full   <- lmer(log_final ~ log_init * treatment + (1 | reef), data = ancova_dat)
ancova_full  <- car::Anova(m_full,  type = 3); print(ancova_full)

m_noint  <- lmer(log_final ~ log_init + treatment + (1 | reef), data = ancova_dat)
ancova_noint <- car::Anova(m_noint, type = 3); print(ancova_noint)

newdat <- ancova_dat %>%
  group_by(treatment) %>%
  summarise(
    xmin = min(log_init, na.rm = TRUE),
    xmax = max(log_init, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(log_init = list(seq(xmin, xmax, length.out = 100))) %>%
  unnest(log_init) %>%
  mutate(
    log_pred = predict(m_noint,
                       newdata = tibble(log_init = log_init, treatment = treatment),
                       re.form = NA),
    init_vol = exp(log_init),
    pred_vol = exp(log_pred)
  )

p_ancova <- ggplot(ancova_dat, aes(x = vol_2019, y = vol_2021, colour = treatment)) +
  geom_point(size = 2.2, alpha = 0.8) +
  geom_line(data = newdat,
            aes(x = init_vol, y = pred_vol, colour = treatment),
            size = 1.1, show.legend = FALSE) +
  scale_x_log10(labels = comma) +
  scale_y_log10(labels = comma) +
  scale_colour_manual(values = cols_trt, name = "Treatment") +
  labs(
    title    = "Initial vs Final Volume by Treatment",
    subtitle = "Mixed-effects ANCOVA with random reef intercept (filtered ≥80% alive)",
    x        = "Initial Volume 2019 (cm³)",
    y        = "Final Volume 2021 (cm³)"
  ) +
  theme_pub(base_size = 14)

show_and_save(p_ancova, file.path(out_dir_fig, "ANCOVA_Init_vs_Final_Volume_by_Treatment.png"))

# ---- 8B. Size-corrected growth ----------------------------------------------
m_b   <- lmer(log(vol_2021) ~ log(vol_2019) + (1 | reef), data = ancova_dat)
b_vol <- fixef(m_b)[["log(vol_2019)"]]

coral_treat2 <- ancova_dat %>%
  mutate(growth_vol_b = vol_2021 / vol_2019^b_vol)

growth_mod <- lmer(growth_vol_b ~ treatment + (1 | reef), data = coral_treat2)
print(car::Anova(growth_mod, type = 3))

p_growth_b <- ggplot(coral_treat2, aes(x = treatment, y = growth_vol_b, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, alpha = 0.95) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.7, colour = "gray30") +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4, fill = "gold") +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(
    title    = expression("Size-corrected Volume Growth: " * m[f] / m[i]^b),
    subtitle = paste0("b = ", round(b_vol, 3), "; random reef intercept; filtered ≥80% alive"),
    x        = "Treatment",
    y        = expression(m[f] / m[i]^b)
  ) +
  theme_pub(base_size = 14)

show_and_save(p_growth_b, file.path(out_dir_fig, "SizeCorrected_Volume_Growth_by_Treatment.png"))

# ============================================================================
# 9. SA-Scaled Growth & ΔV ~ SA ANCOVA (Random Reef) [Filtered] --------------
# ============================================================================
cli::cli_h2("Section 9: SA-scaled growth & ΔV ~ SA ANCOVA (filtered)")

sec9_df <- coral_changes %>%
  dplyr::select(coral_id, delta_volume) %>%
  left_join(coral_wide %>% dplyr::select(coral_id, surface_area_cm2_2019,
                                         volume_cm3_2019, volume_cm3_2021),
            by = "coral_id") %>%
  left_join(meta_df %>% dplyr::select(coral_id, treatment, reef, percent_alive),
            by = "coral_id") %>%
  filter(coral_id %in% keep_ids) %>%
  drop_na(delta_volume, surface_area_cm2_2019, treatment, reef) %>%
  mutate(growth_sa = delta_volume / surface_area_cm2_2019)

m_growth_sa <- lmer(growth_sa ~ treatment + (1 | reef), data = sec9_df)
print(car::Anova(m_growth_sa, type = 3))

p_growth_sa <- ggplot(sec9_df, aes(x = treatment, y = growth_sa, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, alpha = 0.95) +
  geom_jitter(width = 0.15, size = 2, alpha = 0.8, colour = "gray30") +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4, fill = "gold") +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(
    title    = "Surface-Area–Scaled Volume Growth",
    subtitle = expression("(V"[2021] * " - V"[2019] * ") / SA"[2019] * " (filtered ≥80% alive)"),
    x        = "Treatment",
    y        = expression(Delta*V/SA[2019])
  ) +
  theme_pub(base_size = 16)

show_and_save(p_growth_sa, file.path(out_dir_fig, "SA_Scaled_Volume_Growth_by_Treatment.png"))

m_dv_full <- lmer(delta_volume ~ surface_area_cm2_2019 * treatment + (1 | reef), data = sec9_df)
print(car::Anova(m_dv_full, type = 3))

m_dv_par  <- lmer(delta_volume ~ surface_area_cm2_2019 + treatment + (1 | reef), data = sec9_df)
print(car::Anova(m_dv_par, type = 3))

newdat_sa <- sec9_df %>%
  group_by(treatment) %>%
  summarise(
    xmin = min(surface_area_cm2_2019, na.rm = TRUE),
    xmax = max(surface_area_cm2_2019, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  rowwise() %>%
  mutate(surface_area_cm2_2019 = list(seq(xmin, xmax, length.out = 100))) %>%
  unnest(surface_area_cm2_2019) %>%
  mutate(
    pred_deltaV = predict(m_dv_par,
                          newdata = tibble(surface_area_cm2_2019 = surface_area_cm2_2019,
                                           treatment = treatment),
                          re.form = NA)
  )

p_deltaV_sa <- ggplot(sec9_df,
                      aes(x = surface_area_cm2_2019, y = delta_volume, colour = treatment)) +
  geom_point(size = 2.2, alpha = 0.8) +
  geom_line(data = newdat_sa,
            aes(x = surface_area_cm2_2019, y = pred_deltaV, colour = treatment),
            size = 1.2, show.legend = FALSE) +
  scale_colour_manual(values = cols_trt, name = "Treatment") +
  labs(
    title    = expression(Delta*V~" vs. Initial Surface Area"),
    subtitle = "Mixed-effects ANCOVA: ΔV ~ SA_2019 + treatment + (1|reef); filtered ≥80% alive",
    x        = expression("Surface Area 2019 (cm"^2*")"),
    y        = expression(Delta*Volume~" (cm"^3*")")
  ) +
  theme_pub(base_size = 16)

show_and_save(p_deltaV_sa, file.path(out_dir_fig, "DeltaVolume_vs_SA_ANCOVA.png"))

# ---- 10. Export tidy growth data --------------------------------------------
cli::cli_h2("Exporting tidy growth data")

coral_growth_df <- coral_changes %>%
  left_join(meta_df, by = "coral_id") %>%
  mutate(size_corrected_volume_growth = delta_volume / surface_area_cm2_2019) %>%
  filter(coral_id %in% keep_ids) %>%
  dplyr::select(coral_id, treatment, reef, percent_alive,
                delta_surface_area, delta_volume, delta_max_height, delta_interstitial,
                size_corrected_volume_growth)

write_csv(coral_growth_df,
          here("data/MRB Amount/coral_growth_surface_area_change_filtered.csv"))

# ---- 11. FINAL EXPORT OBJECT (growth) ---------------------------------------
coral_growth <- coral_changes %>%
  left_join(meta_df, by = "coral_id") %>%
  left_join(
    coral_treat2 %>% dplyr::select(coral_id, growth_vol_b),
    by = "coral_id"
  ) %>%
  left_join(
    sec9_df %>% dplyr::select(coral_id, growth_sa),
    by = "coral_id"
  ) %>%
  mutate(size_corrected_volume_growth = growth_sa) %>%
  filter(coral_id %in% keep_ids) %>%
  dplyr::select(
    coral_id, treatment, reef, percent_alive,
    delta_surface_area, delta_volume, delta_max_height, delta_interstitial,
    size_corrected_volume_growth,
    growth_vol_b
  )

dir.create(here("data", "processed"), showWarnings = FALSE, recursive = TRUE)
saveRDS(coral_growth, here("data/processed/coral_growth.rds"))
write_csv(coral_growth, here("data/processed/coral_growth.csv"))

cli::cli_alert_success("Exported coral_growth (RDS & CSV).")

# ============================================================================
# 13–17. Physiology ↔ Growth Integration, Correlations, PCA, Mixed Models -----
# ============================================================================

cli::cli_h2("Section 13: Load & clean physiology data")

physio_file <- here("data", "MRB Amount", "1. amount_master_phys_data_v5.csv")
physio_df <- read_csv(physio_file, show_col_types = FALSE) %>%
  mutate(coral_id = strip_fe(as.character(coral_id)))

# ---- 14. Merge Physiology with Growth & Select Metrics ----------------------
cli::cli_h2("Section 14: Merge physiology with growth metrics (filtered set)")

cg_metrics <- coral_growth %>% dplyr::select(-treatment, -reef, -percent_alive)

coral_physio_df <- physio_df %>%
  left_join(meta_df,    by = "coral_id") %>%
  left_join(cg_metrics, by = "coral_id") %>%
  filter(coral_id %in% keep_ids) %>%
  mutate(
    treatment = fct_drop(factor(treatment)),
    reef      = factor(reef)
  )

physio_vars <- c("protein_mg_cm2", "carb_mg_cm2", "zoox_cells_cm2", "afdw_mg_cm2")
growth_vars <- c("growth_vol_b")

physio_metrics_df <- coral_physio_df %>%
  dplyr::select(coral_id, reef, treatment, percent_alive,
                dplyr::all_of(physio_vars), dplyr::all_of(growth_vars))

cli::cli_h2("physio_metrics_df (filtered ≥80% alive) -- full print")
print(physio_metrics_df %>% arrange(coral_id), n = Inf)

write_csv(coral_physio_df,
          file.path(out_dir_phys, "merged_physio_growth_filtered.csv"))
write_csv(physio_metrics_df,
          file.path(out_dir_phys, "physio_metrics_plus_growth_filtered.csv"))

# ---- 15. Correlations & Pairwise Plots --------------------------------------
cli::cli_h2("Section 15: Correlation / pairs plot")

pairs_df <- physio_metrics_df %>%
  dplyr::select(dplyr::all_of(physio_vars), dplyr::all_of(growth_vars)) %>%
  mutate(across(everything(), as.numeric)) %>%
  drop_na()

panel_cor <- function(data, mapping, digits = 2, ...) {
  x <- data[[rlang::as_name(mapping$x)]]
  y <- data[[rlang::as_name(mapping$y)]]
  r <- suppressWarnings(cor(x, y, use = "pairwise.complete.obs"))
  ggplot() +
    annotate("text", x = .5, y = .5,
             label = formatC(r, format = "f", digits = digits), size = 4) +
    theme_void()
}
panel_smooth <- function(data, mapping, ...) {
  ggplot(data, mapping) +
    geom_point(alpha = 0.6, size = 1.2) +
    geom_smooth(method = "lm", se = FALSE, linewidth = 0.5) +
    theme_pub()
}
panel_diag <- function(data, mapping, ...) {
  ggplot(data, mapping) +
    geom_density(linewidth = 0.6, fill = "grey85") +
    theme_pub()
}

p_pairs <- GGally::ggpairs(
  pairs_df,
  lower = list(continuous = panel_smooth),
  diag  = list(continuous = panel_diag),
  upper = list(continuous = panel_cor),
  title = "Physiology & Growth Metrics: Pairwise Relationships (Filtered ≥80% alive)",
  progress = FALSE
)

show_and_save(p_pairs,
              file.path(out_dir_phys, "physio_growth_pairs.png"),
              w = 10, h = 10)

# ---- 16. PCA on Physio + Growth ---------------------------------------------
cli::cli_h2("Section 16: PCA of physiology + growth metrics")

pca_input <- physio_metrics_df %>%
  dplyr::select(dplyr::all_of(physio_vars), dplyr::all_of(growth_vars)) %>%
  drop_na()

pca_res <- prcomp(pca_input, scale. = TRUE)

anchor_var <- if ("size_corrected_volume_growth" %in% names(pca_input))
  "size_corrected_volume_growth" else growth_vars[1]

flip_sign <- sign(cor(pca_res$x[, 1],
                      pca_input[[anchor_var]],
                      use = "pairwise.complete.obs"))

scores_fl   <- pca_res$x
rot_fl      <- pca_res$rotation
scores_fl[,1] <- scores_fl[,1] * flip_sign
rot_fl[,1]    <- rot_fl[,1]    * flip_sign

var_exp  <- pca_res$sdev^2 / sum(pca_res$sdev^2)
scree_df <- tibble(PC = paste0("PC", seq_along(var_exp)),
                   variance = var_exp)

p_scree <- ggplot(scree_df, aes(PC, variance)) +
  geom_col() +
  geom_text(aes(label = round(variance, 2)),
            vjust = -0.4, size = 3) +
  labs(title = "Scree Plot: Physio + Growth PCA",
       y = "Proportion Variance Explained") +
  theme_pub()

show_and_save(p_scree,
              file.path(out_dir_phys, "physio_growth_pca_scree.png"),
              w = 6, h = 4)

loadings_df <- as_tibble(rot_fl, rownames = "metric") %>%
  dplyr::select(metric, PC1, PC2)

p_loadings <- loadings_df %>%
  pivot_longer(cols = c(PC1, PC2),
               names_to = "PC", values_to = "loading") %>%
  ggplot(aes(x = reorder(metric, loading), y = loading, fill = PC)) +
  geom_col(position = "dodge") +
  coord_flip() +
  labs(title = "PCA Loadings (PC1 & PC2): Physio + Growth",
       x = NULL, y = "Loading") +
  theme_pub()

show_and_save(p_loadings,
              file.path(out_dir_phys, "physio_growth_pca_loadings.png"),
              w = 8, h = 4)

physio_metrics_df <- physio_metrics_df %>%
  mutate(
    PC1_physio_growth = scores_fl[, 1],
    PC2_physio_growth = scores_fl[, 2]
  )

# ---- 16b. PCA biplot (PC1 vs PC2) with convex hulls & clean labels ----------
cli::cli_h3("Section 16b: PCA biplot")

score_df <- tibble(
  coral_id  = physio_metrics_df$coral_id,
  treatment = physio_metrics_df$treatment,
  PC1 = scores_fl[, 1],
  PC2 = scores_fl[, 2]
)

load_df <- as_tibble(rot_fl[, 1:2], rownames = "metric") %>%
  dplyr::select(metric, PC1, PC2) %>%
  mutate(
    label = dplyr::recode(metric,
                          protein_mg_cm2 = "Protein~(mg~cm^{-2})",
                          carb_mg_cm2    = "Carbohydrate~(mg~cm^{-2})",
                          zoox_cells_cm2 = "Zooxanthellae~(cells~cm^{-2})",
                          afdw_mg_cm2    = "Tissue~biomass~(AFDW~mg~cm^{-2})",
                          growth_vol_b   = "Growth",
                          .default       = metric)
  )

# scale arrows
arrow_mult <- 0.9 * max(abs(c(score_df$PC1, score_df$PC2))) /
  max(abs(c(load_df$PC1, load_df$PC2)))
load_df <- load_df %>%
  mutate(PC1 = PC1 * arrow_mult,
         PC2 = PC2 * arrow_mult)

# convex hulls with guard
hull_df <- score_df %>%
  group_by(treatment) %>%
  filter(n() >= 3) %>%
  slice(chull(PC1, PC2)) %>%
  ungroup()

pc1_axis_lab <- paste0("PC1 (", scales::percent(var_exp[1], accuracy = 0.1), ")")
pc2_axis_lab <- paste0("PC2 (", scales::percent(var_exp[2], accuracy = 0.1), ")")

p_biplot <- ggplot(score_df, aes(PC1, PC2, colour = treatment)) +
  geom_polygon(data = hull_df,
               aes(PC1, PC2, fill = treatment, group = treatment),
               alpha = 0.12, colour = NA, show.legend = FALSE) +
  geom_point(size = 2.6, alpha = 0.9) +
  geom_segment(data = load_df,
               aes(x = 0, y = 0, xend = PC1, yend = PC2),
               arrow = arrow(length = unit(0.02, "npc")),
               linewidth = 0.6, colour = "grey30",
               inherit.aes = FALSE) +
  geom_text(data = load_df,
            aes(x = PC1, y = PC2, label = label),
            parse = TRUE,
            size = 3.2, colour = "grey15", vjust = -0.35,
            inherit.aes = FALSE) +
  scale_colour_manual(values = cols_trt, name = "Treatment") +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(title = "PCA Biplot: Physiology & Growth Metrics",
       x = pc1_axis_lab, y = pc2_axis_lab) +
  theme_pub()

show_and_save(p_biplot,
              file.path(out_dir_phys, "physio_growth_pca_biplot.png"),
              w = 7.5, h = 6.5)

# ---- 16c. PC1 loadings + PC1 by treatment (paired figure) -------------------
cli::cli_h3("Section 16c: PC1 loadings + scores by treatment")

pretty_labs <- c(
  protein_mg_cm2  = "Protein~(mg~cm^{-2})",
  carb_mg_cm2     = "Carbohydrate~(mg~cm^{-2})",
  zoox_cells_cm2  = "Zooxanthellae~(cells~cm^{-2})",
  afdw_mg_cm2     = "Tissue~biomass~(AFDW~mg~cm^{-2})",
  growth_vol_b    = "Growth"
)

load_pc1 <- rot_fl %>%
  as.data.frame() %>%
  tibble::rownames_to_column("metric") %>%
  dplyr::select(metric, loading = PC1) %>%
  mutate(metric_lab = dplyr::recode(metric, !!!pretty_labs),
         metric_lab = factor(metric_lab, levels = metric_lab[order(loading)]))

p_load_pc1 <- ggplot(load_pc1, aes(x = loading, y = metric_lab)) +
  geom_segment(aes(x = 0, xend = loading, y = metric_lab, yend = metric_lab),
               linewidth = 0.7, colour = "grey55") +
  geom_point(size = 3, colour = "black") +
  scale_y_discrete(labels = scales::label_parse()) +
  labs(x = "Loading on coral condition (PC1coral)", y = NULL) +
  theme_pub() +
  theme(
    axis.text.y  = element_text(size = 14),
    axis.text.x  = element_text(size = 13),
    axis.title.x = element_text(size = 16, face = "bold")
  )


pc1_score_lab <- paste0("PC1 score (", scales::percent(var_exp[1], accuracy = 0.1), ")")

# Build the data for the PC1-by-treatment plot
pc1_df <- score_df %>%
  dplyr::select(treatment, PC1) %>%
  dplyr::mutate(treatment = forcats::fct_drop(factor(treatment),
                                              only = c("1","3","6"))) %>%
  dplyr::arrange(treatment)

p_pc1_trt <- ggplot(pc1_df, aes(x = treatment, y = PC1, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.22, fill = "white", outlier.shape = NA, linewidth = 0.6) +
  geom_jitter(width = 0.14, size = 2, alpha = 0.65, colour = "grey30") +
  stat_summary(fun = mean, geom = "point", shape = 23, size = 4,
               aes(fill = treatment), colour = "black") +
  scale_fill_manual(values = cols_trt, guide = "none") +
  scale_x_discrete(drop = FALSE) +
  labs(x = "Number of corals", y = pc1_score_lab) +
  theme_pub() +
  theme(
    axis.text.x  = element_text(size = 13),
    axis.text.y  = element_text(size = 13),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold")
  )

paired_pc1 <- p_load_pc1 + p_pc1_trt +
  patchwork::plot_layout(widths = c(0.42, 0.58)) +
  patchwork::plot_annotation(tag_levels = "A")

show_and_save(paired_pc1,
              file.path(out_dir_phys, "pc1_loadings_and_scores_paired.png"),
              w = 8, h = 5)

# ALSO export as Figure 4 to publication folder
pub_dir <- here::here("output", "figures_mrb", "publication")
dir.create(pub_dir, recursive = TRUE, showWarnings = FALSE)

# Use the actual paired PC1 plot as Figure 4
ggsave(
  file.path(pub_dir, "Figure4.png"),
  paired_pc1,
  width = 8, height = 5, dpi = 600, bg = "white"
)
ggsave(
  file.path(pub_dir, "Figure4.pdf"),
  paired_pc1,
  width = 8, height = 5, device = cairo_pdf, bg = "white"
)
cli::cli_alert_success("Saved coral PCA plots (analysis + publication Figure 4).")

# ---- 17. Mixed Models: Physio & PCA scores ~ treatment + (1|reef) -----------
cli::cli_h2("Section 17: Mixed models (physio & PCA scores ~ treatment + (1|reef))")

# helper for tidy fixed effects
safe_tidy <- function(tt) {
  need <- c("term","estimate","conf.low","conf.high","statistic","p.value")
  miss <- setdiff(need, names(tt))
  if (length(miss)) tt[miss] <- NA_real_
  tt %>%
    filter(term != "(Intercept)") %>%
    dplyr::select(dplyr::all_of(need))
}

# single std_anova defined ONCE (used again in Section 18)
std_anova <- function(x){
  df <- as.data.frame(x) %>% tibble::rownames_to_column("term")
  need <- c("Df","F value","Chisq","Pr(>F)","Pr(>Chisq)")
  miss <- setdiff(need, names(df))
  if (length(miss)) df[miss] <- NA_real_
  df %>%
    mutate(
      statistic = coalesce(`F value`, Chisq),
      p.value   = coalesce(`Pr(>F)`, `Pr(>Chisq)`)
    ) %>%
    dplyr::select(term, Df, statistic, p.value)
}

metrics_all <- c(physio_vars, "PC1_physio_growth", "PC2_physio_growth")

fit_mm <- function(response, df) {
  form <- as.formula(paste(response, "~ treatment + (1 | reef)"))
  m    <- lmer(form, data = df,
               control = lmerControl(check.conv.singular = "ignore"))
  tibble(
    metric = response,
    model  = list(m),
    anova  = list(car::Anova(m, type = 3)),
    tidy   = list(safe_tidy(broom.mixed::tidy(m, effects = "fixed", conf.int = TRUE))),
    glance = list(broom.mixed::glance(m))
  )
}

mm_results <- map_dfr(metrics_all, fit_mm, df = physio_metrics_df)

mm_table <- mm_results %>%
  unnest(tidy) %>%
  dplyr::select(metric, term, estimate, conf.low, conf.high, statistic, p.value)

write_csv(mm_table,
          file.path(out_dir_phys, "mixed_model_fixed_effects.csv"))

anova_table <- mm_results %>%
  mutate(anova_tbl = map(anova, std_anova)) %>%
  unnest(anova_tbl)

write_csv(anova_table,
          file.path(out_dir_phys, "mixed_model_typeIII_tests.csv"))

treat_tests <- anova_table %>%
  filter(term == "treatment") %>%
  mutate(
    p.BH = p.adjust(p.value, method = "BH"),
    sig  = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""
    )
  )

cli::cli_h3("Treatment effect (Type III)")
print(treat_tests)

write_csv(treat_tests,
          file.path(out_dir_phys, "treatment_effect_only_anova.csv"))

# Plots
p_physio_trt <- physio_metrics_df %>%
  pivot_longer(cols = dplyr::all_of(physio_vars),
               names_to = "metric",
               values_to = "value") %>%
  ggplot(aes(x = treatment, y = value, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, alpha = 0.95) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.7, colour = "gray30") +
  facet_wrap(~ metric, scales = "free_y") +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(title = "Physiology Metrics by Treatment (≥80% alive)",
       x = "Treatment", y = "Value") +
  theme_pub(base_size = 13)

show_and_save(p_physio_trt,
              file.path(out_dir_phys, "physio_by_treatment.png"),
              w = 10, h = 8)

p_pca_trt <- physio_metrics_df %>%
  pivot_longer(cols = c(PC1_physio_growth, PC2_physio_growth),
               names_to = "PC",
               values_to = "score") %>%
  ggplot(aes(x = treatment, y = score, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, alpha = 0.95) +
  geom_jitter(width = 0.15, size = 1.8, alpha = 0.7, colour = "gray30") +
  facet_wrap(~ PC, scales = "free_y") +
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(title = "PCA Scores (PC1 & PC2) by Treatment",
       x = "Treatment", y = "Score") +
  theme_pub(base_size = 13)

show_and_save(p_pca_trt,
              file.path(out_dir_phys, "pca_scores_by_treatment.png"),
              w = 8, h = 6)

cli::cli_alert_success("Section 17 complete: mixed models + plots exported.")


# ============================================================================
# 17b. Univariate models for each physiological/growth metric ~ treatment ----
# ============================================================================

cli::cli_h2("Section 17b: Univariate treatment effects for individual coral metrics")

# Define clean, publication-ready labels for output and figures
pretty_labs <- c(
  protein_mg_cm2  = "Protein~(mg~cm^{-2})",
  carb_mg_cm2     = "Carbohydrate~(mg~cm^{-2})",
  zoox_cells_cm2  = "Zooxanthellae~(cells~cm^{-2})",
  afdw_mg_cm2     = "Tissue~biomass~(AFDW~mg~cm^{-2})",
  growth_vol_b    = "Growth"
)

pretty_labels_gt <- c(
  protein_mg_cm2  = "Protein (mg cm⁻²)",
  carb_mg_cm2     = "Carbohydrate (mg cm⁻²)",
  zoox_cells_cm2  = "Zooxanthellae (cells cm⁻²)",
  afdw_mg_cm2     = "Tissue biomass (AFDW mg cm⁻²)",
  growth_vol_b    = "Growth"
)

# Prepare long-form data
univar_df <- physio_metrics_df %>%
  dplyr::select(coral_id, reef, treatment, all_of(physio_vars), growth_vol_b) %>%
  pivot_longer(cols = -c(coral_id, reef, treatment),
               names_to = "metric", values_to = "value") %>%
  drop_na() %>%
  mutate(metric_label = pretty_labs[metric])

# Fit LMMs and extract ANOVA tables
univar_anova <- univar_df %>%
  group_by(metric) %>%
  group_modify(~ {
    m <- lmer(value ~ treatment + (1 | reef), data = .x,
              control = lmerControl(check.conv.singular = "ignore"))
    aov_tbl <- std_anova(car::Anova(m, type = 3))
    aov_tbl <- aov_tbl %>% filter(term == "treatment")
    aov_tbl$metric <- unique(.x$metric)
    aov_tbl
  }) %>%
  ungroup() %>%
  relocate(metric, .before = term) %>%
  mutate(
    p.BH = p.adjust(p.value, method = "BH"),
    sig  = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""
    ),
    metric_pretty = pretty_labels_gt[metric]
  )

# Save raw table
write_csv(univar_anova, file.path(out_dir_phys, "univariate_anova_treatment_effects.csv"))


# ----------------------------------------------------------------------------
# Create publication-quality gt table
# ----------------------------------------------------------------------------
univar_gt <- univar_anova %>%
  dplyr::select(metric_pretty, Df, statistic, p.value, sig) %>%  # <- removed p.BH
  arrange(p.value) %>%
  gt::gt() %>%
  gt::tab_header(
    title = gt::md("**Treatment effects on individual coral metrics**"),
    subtitle = "Univariate linear mixed-effects models with reef as random intercept"
  ) %>%
  gt::cols_label(
    metric_pretty = "Response Variable",
    Df            = "df",
    statistic     = "F",
    p.value       = "p",
    sig           = ""
  ) %>%
  gt::fmt_number(columns = c(statistic, p.value), decimals = 3) %>%  # <- removed p.BH
  gt::tab_style(
    style = gt::cell_text(weight = "bold"),
    locations = gt::cells_body(columns = sig, rows = sig != "")
  )

# Save
gt::gtsave(univar_gt, file.path(out_dir_phys, "univariate_anova_treatment_effects.html"))
gt::gtsave(univar_gt, file.path(out_dir_phys, "univariate_anova_treatment_effects.png"))

# ----------------------------------------------------------------------------
# Visualization: Violin plots
# ----------------------------------------------------------------------------
# --- Prepare long-form data (use plain, publication labels for facets) -------
pretty_facet <- c(
  protein_mg_cm2  = "Protein (mg cm⁻²)",
  carb_mg_cm2     = "Carbohydrate (mg cm⁻²)",
  zoox_cells_cm2  = "Zooxanthellae (cells cm⁻²)",
  afdw_mg_cm2     = "Tissue biomass (AFDW mg cm⁻²)",
  growth_vol_b    = "Growth"
)

# desired facet order
facet_levels <- pretty_facet[c(physio_vars, "growth_vol_b")]

univar_df <- physio_metrics_df %>%
  dplyr::select(coral_id, reef, treatment, dplyr::all_of(physio_vars), growth_vol_b) %>%
  tidyr::pivot_longer(cols = -c(coral_id, reef, treatment),
                      names_to = "metric", values_to = "value") %>%
  tidyr::drop_na() %>%
  dplyr::mutate(
    metric_label = factor(pretty_facet[metric], levels = facet_levels)
  )

# --- Visualization: Violin plots (no parsing needed) -------------------------
p_univar_violin <- ggplot(univar_df, aes(x = treatment, y = value, fill = treatment)) +
  geom_violin(trim = FALSE, alpha = 0.6, colour = NA) +
  geom_boxplot(width = 0.2, fill = "white", outlier.shape = NA, linewidth = 0.5) +
  geom_jitter(width = 0.15, size = 1.5, alpha = 0.7, colour = "gray30") +
  facet_wrap(~ metric_label, scales = "free_y") +   # <- plain labels, nice superscripts
  scale_fill_manual(values = cols_trt, guide = "none") +
  labs(x = "Number of corals", y = "Performance metric") +
  theme_pub(base_size = 13)

show_and_save(
  p_univar_violin,
  file.path(out_dir_phys, "univariate_metric_by_treatment.png"),
  w = 10, h = 8
)

# ALSO export as Supplemental Figure S1 to publication folder
pub_dir_supp <- here::here("output", "figures_mrb", "publication", "supplemental")
dir.create(pub_dir_supp, recursive = TRUE, showWarnings = FALSE)

ggsave(
  file.path(pub_dir_supp, "FigureS1.png"),
  p_univar_violin,
  width = 10, height = 8, dpi = 600, bg = "white"
)
ggsave(
  file.path(pub_dir_supp, "FigureS1.pdf"),
  p_univar_violin,
  width = 10, height = 8, device = cairo_pdf, bg = "white"
)

cli::cli_alert_success("Section 17b complete: univariate ANOVA results and figure exported (+ Supplemental Figure S1).")


# ---- 18. Summary table of treatment effects (physio, PCA & growth) ----------
cli::cli_h2("Section 18: Treatment-effect p-values (physio, PCA, growth)")

fmt_p <- function(p) ifelse(is.na(p), NA_character_,
                            scales::pvalue(p, accuracy = 0.001))

if (!exists("anova_table")) stop("anova_table not found (run Section 17 first).")

treat_tests_physio <- anova_table %>%
  filter(term == "treatment") %>%
  mutate(source = "physio/PCA")

growth_models <- list(
  log_final_volume        = if (exists("m_noint"))    car::Anova(m_noint,  type = 3) else NULL,
  growth_vol_b            = if (exists("growth_mod")) car::Anova(growth_mod, type = 3) else NULL,
  growth_sa               = if (exists("m_growth_sa"))car::Anova(m_growth_sa, type = 3) else NULL,
  delta_volume_par_ANCOVA = if (exists("m_dv_par"))   car::Anova(m_dv_par, type = 3) else NULL
)

treat_tests_growth <- imap_dfr(growth_models, function(aov_obj, lab){
  if (is.null(aov_obj)) return(NULL)
  std_anova(aov_obj) %>%
    filter(term == "treatment") %>%
    mutate(metric = lab, source = "growth")
})

summary_tbl <- bind_rows(treat_tests_physio, treat_tests_growth) %>%
  mutate(
    p.BH   = p.adjust(p.value, method = "BH"),
    sig    = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE            ~ ""
    ),
    p_fmt   = fmt_p(p.value),
    pBH_fmt = fmt_p(p.BH)
  ) %>%
  dplyr::select(source, metric, Df, statistic, p.value, p_fmt, p.BH, pBH_fmt, sig) %>%
  arrange(p.value)

cli::cli_h3("Overall treatment tests (Type III) across metrics")
print(summary_tbl)

write_csv(summary_tbl,
          file.path(out_dir_phys, "section18_treatment_effect_summary_all.csv"))
write_csv(treat_tests_physio,
          file.path(out_dir_phys, "section18_treatment_effect_physio_pca.csv"))
write_csv(treat_tests_growth,
          file.path(out_dir_phys, "section18_treatment_effect_growth.csv"))

cli::cli_alert_success("Section 18 complete: combined treatment-effect table saved & printed.")



