#!/usr/bin/env Rscript
# ==============================================================================
# File:    archive_exploratory_outputs.R
# Purpose: Move non-manuscript figures/tables to archive/ directory
# Author:  Adrian Stier
# Date:    2025-10-21
# ==============================================================================

# This script helps organize output files by:
# 1. Identifying which figures/tables are in the manuscript
# 2. Moving exploratory/diagnostic outputs to archive/
# 3. Keeping only manuscript outputs in output/

library(here)
library(fs)
library(cli)

# ==============================================================================
# Define manuscript figures (these stay in output/)
# ==============================================================================

manuscript_figures <- c(
  # Main text figures
  "three_panel_community_summary",       # Fig 1: Abundance, richness, rarefied
  "community_abundance_plot",            # Fig 1 component
  "species_richness",                    # Fig 1 component
  "rarefied_richness",                   # Fig 1 component

  "species_observed_vs_expected",        # Fig 2: Species scaling deviations
  "top30_observed_vs_expected_all",      # Fig 2: Top 30 species

  "NMDS_bray",                           # Fig 3: NMDS ordination
  "NMDS_gower",                          # Fig 3: Alternative distance

  "pc1_loadings_and_scores_paired",      # Fig 4: Coral PC1
  "pca_scores_by_treatment",             # Fig 4: Treatment effects

  "PCA_commPC1_vs_condPC1_oriented",     # Fig 5: CAFI PC1 vs Coral PC1
  "reef_level_PC1_scatter_by_treatment", # Fig 5: Reef-level patterns

  "PC1_loadings_COMMUNITY",              # Fig 6: CAFI species loadings
  "species_performance_corr_heatmap_sqrt", # Fig 6: Species correlations

  # Supplementary figures
  "physio_by_treatment",                 # Fig S1: Trait distributions
  "univariate_metric_by_treatment",      # Fig S1: Alternative version
  "species_performance_corr_heatmap_sqrt_byGroup" # Table S2: Full heatmap
)

manuscript_tables <- c(
  # Supplementary tables
  "univariate_anova_treatment_effects",  # Table S1: Treatment effects
  "treatment_effect_only_anova",         # Table S1: Simplified version
  "univariate_lmm_treatment_effects",    # Table S1: Mixed model version
  "species_performance_corr_heatmap"     # Table S2: Correlation data
)

# ==============================================================================
# Archive exploratory outputs
# ==============================================================================

archive_exploratory <- function(dry_run = TRUE) {

  cli_h1("Archive Exploratory Outputs")

  # Get all figures and tables
  all_figs <- dir_ls(here("output", "figures"), recurse = TRUE, type = "file")
  all_tabs <- dir_ls(here("output", "tables"), recurse = TRUE, type = "file")

  if (length(all_figs) == 0 && length(all_tabs) == 0) {
    cli_alert_warning("No output files found. Run analyses first.")
    return(invisible(NULL))
  }

  cli_alert_info("Found {length(all_figs)} figure files")
  cli_alert_info("Found {length(all_tabs)} table files")

  # Identify manuscript vs exploratory files
  manuscript_fig_patterns <- paste0("(", paste(manuscript_figures, collapse = "|"), ")")
  manuscript_tab_patterns <- paste0("(", paste(manuscript_tables, collapse = "|"), ")")

  # Categorize figures
  fig_to_keep <- all_figs[grepl(manuscript_fig_patterns, basename(all_figs))]
  fig_to_archive <- setdiff(all_figs, fig_to_keep)

  # Categorize tables
  tab_to_keep <- all_tabs[grepl(manuscript_tab_patterns, basename(all_tabs))]
  tab_to_archive <- setdiff(all_tabs, tab_to_keep)

  # Report
  cli_h2("Manuscript outputs (keeping in output/)")
  cli_alert_success("{length(fig_to_keep)} manuscript figures")
  cli_alert_success("{length(tab_to_keep)} manuscript tables")

  cli_h2("Exploratory outputs (archiving)")
  cli_alert_warning("{length(fig_to_archive)} exploratory figures")
  cli_alert_warning("{length(tab_to_archive)} exploratory tables")

  # Archive files
  if (length(fig_to_archive) > 0) {
    cli_h3("Archiving figures")
    for (fig in fig_to_archive) {
      dest <- here("archive", "exploratory_figures", basename(fig))
      if (dry_run) {
        cli_alert_info("Would move: {basename(fig)}")
      } else {
        file_move(fig, dest)
        cli_alert_success("Archived: {basename(fig)}")
      }
    }
  }

  if (length(tab_to_archive) > 0) {
    cli_h3("Archiving tables")
    for (tab in tab_to_archive) {
      dest <- here("archive", "exploratory_tables", basename(tab))
      if (dry_run) {
        cli_alert_info("Would move: {basename(tab)}")
      } else {
        file_move(tab, dest)
        cli_alert_success("Archived: {basename(tab)}")
      }
    }
  }

  # Archive .rds objects
  rds_files <- dir_ls(here("output"), glob = "*.rds", recurse = TRUE)
  if (length(rds_files) > 0) {
    cli_h3("Archiving R objects (.rds)")
    for (rds in rds_files) {
      dest <- here("archive", "intermediate_outputs", basename(rds))
      if (dry_run) {
        cli_alert_info("Would move: {basename(rds)}")
      } else {
        file_move(rds, dest)
        cli_alert_success("Archived: {basename(rds)}")
      }
    }
  }

  # Archive session info files
  session_files <- dir_ls(here("output"), glob = "*sessionInfo*", recurse = TRUE)
  if (length(session_files) > 0) {
    cli_h3("Archiving session info")
    for (session in session_files) {
      dest <- here("archive", "intermediate_outputs", basename(session))
      if (dry_run) {
        cli_alert_info("Would move: {basename(session)}")
      } else {
        file_move(session, dest)
        cli_alert_success("Archived: {basename(session)}")
      }
    }
  }

  if (dry_run) {
    cli_rule()
    cli_alert_warning("DRY RUN MODE - No files were moved")
    cli_alert_info("To actually move files, run:")
    cli_alert_info("  archive_exploratory(dry_run = FALSE)")
  } else {
    cli_rule()
    cli_alert_success("Archiving complete!")
    cli_alert_info("Manuscript outputs remain in output/")
    cli_alert_info("Exploratory outputs moved to archive/")
  }

  invisible(list(
    kept_figs = fig_to_keep,
    kept_tabs = tab_to_keep,
    archived_figs = fig_to_archive,
    archived_tabs = tab_to_archive
  ))
}

# ==============================================================================
# Restore archived files (if needed)
# ==============================================================================

restore_archived <- function(dry_run = TRUE) {

  cli_h1("Restore Archived Outputs")

  archived_figs <- dir_ls(here("archive", "exploratory_figures"), type = "file")
  archived_tabs <- dir_ls(here("archive", "exploratory_tables"), type = "file")
  archived_objs <- dir_ls(here("archive", "intermediate_outputs"), type = "file")

  total <- length(archived_figs) + length(archived_tabs) + length(archived_objs)

  if (total == 0) {
    cli_alert_warning("No archived files found")
    return(invisible(NULL))
  }

  cli_alert_info("Found {total} archived files")

  if (dry_run) {
    cli_alert_warning("DRY RUN MODE - No files will be restored")
    cli_alert_info("To actually restore files, run:")
    cli_alert_info("  restore_archived(dry_run = FALSE)")
  } else {
    # Restore figures
    for (fig in archived_figs) {
      dest <- here("output", "figures", basename(fig))
      file_move(fig, dest)
    }
    # Restore tables
    for (tab in archived_tabs) {
      dest <- here("output", "tables", basename(tab))
      file_move(tab, dest)
    }
    # Restore objects
    for (obj in archived_objs) {
      dest <- here("output", basename(obj))
      file_move(obj, dest)
    }
    cli_alert_success("Restored {total} files to output/")
  }

  invisible(NULL)
}

# ==============================================================================
# Main execution
# ==============================================================================

if (!interactive()) {
  # Run in dry-run mode by default when called as script
  cli_alert_info("Running in DRY RUN mode...")
  cli_alert_info("Review the output, then run with dry_run = FALSE to execute")
  archive_exploratory(dry_run = TRUE)
}

# ==============================================================================
# Usage examples
# ==============================================================================

# Interactive usage:
# 1. Preview what would be archived (dry run):
#    archive_exploratory(dry_run = TRUE)
#
# 2. Actually archive files:
#    archive_exploratory(dry_run = FALSE)
#
# 3. Restore archived files if needed:
#    restore_archived(dry_run = FALSE)
