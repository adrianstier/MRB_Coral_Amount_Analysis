#!/usr/bin/env Rscript
# ==============================================================================
# Master Script: Run All Manuscript Analyses
# Stier et al. 2025 - Habitat Quantity Drives Community Assembly
#
# This script runs all analyses in the correct order to reproduce manuscript
# results (Figures 1-6, Figure S1, Tables S1-S2)
#
# USAGE:
#   Rscript scripts/run_manuscript_analyses.R
#
# Or in R console:
#   source("scripts/run_manuscript_analyses.R")
#
# OUTPUT:
#   - output/figures/Figure1-6.pdf/png
#   - output/figures/supplemental/FigureS1.pdf/png
#   - output/tables/TableS1-S2.csv
#   - output/tables/*.csv (additional results)
# ==============================================================================

# Record start time
start_time <- Sys.time()

cat("\n")
cat("=======================================================================\n")
cat("  STIER ET AL. 2025 - MANUSCRIPT ANALYSIS PIPELINE\n")
cat("  Habitat Quantity Drives Community Assembly and Feedbacks to\n")
cat("  Coral Performance in Reef Systems\n")
cat("=======================================================================\n")
cat("\nStarted:", format(start_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("\n")

# Setup ------------------------------------------------------------------------

# Required packages
required_packages <- c(
  "tidyverse",  # Data manipulation and visualization
  "here",       # Path management
  "MASS",       # Negative binomial models
  "emmeans",    # Post-hoc contrasts
  "vegan",      # Community ecology (NMDS, PERMANOVA, rarefaction)
  "lme4",       # Mixed-effects models
  "lmerTest",   # P-values for lmer
  "patchwork",  # Combine plots
  "ggrepel",    # Text labels
  "corrplot"    # Correlation heatmaps
)

# Check and install missing packages
cat("Checking required packages...\n")
missing_pkgs <- required_packages[!required_packages %in% installed.packages()[,"Package"]]

if (length(missing_pkgs) > 0) {
  cat("  Installing missing packages:", paste(missing_pkgs, collapse = ", "), "\n")
  install.packages(missing_pkgs, repos = "https://cloud.r-project.org/")
}

cat("✓ All required packages available\n\n")

# Analysis scripts (in order) --------------------------------------------------

scripts <- c(
  "01_cafi_abundance_richness.R",    # Figure 1, Figure 2
  "02_community_composition.R",       # Figure 3
  "03_coral_performance.R",           # Figure 4, Figure S1, Table S1
  "04_cafi_coral_integration.R"       # Figure 5, Figure 6, Table S2
)

script_descriptions <- c(
  "CAFI abundance and species richness",
  "Community composition (NMDS, PERMANOVA)",
  "Coral performance (growth, physiology, PCA)",
  "CAFI-coral integration (feedback effects)"
)

# Run analyses -----------------------------------------------------------------

results <- list()
errors <- character()

for (i in seq_along(scripts)) {
  script <- scripts[i]
  desc <- script_descriptions[i]

  cat("\n")
  cat("-----------------------------------------------------------------------\n")
  cat("Running:", desc, "\n")
  cat("Script: ", script, "\n")
  cat("-----------------------------------------------------------------------\n")

  tryCatch({
    # Source script
    source(here::here("scripts", script), echo = FALSE)

    results[[script]] <- list(
      status = "SUCCESS",
      script = script,
      description = desc
    )

    cat("\n✓ COMPLETED:", script, "\n")

  }, error = function(e) {
    error_msg <- paste0("ERROR in ", script, ": ", e$message)
    errors <- c(errors, error_msg)

    results[[script]] <- list(
      status = "ERROR",
      script = script,
      description = desc,
      error = e$message
    )

    cat("\n✗ ERROR:", script, "\n")
    cat("  ", e$message, "\n")
  })
}

# Summary ----------------------------------------------------------------------

end_time <- Sys.time()
elapsed <- as.numeric(difftime(end_time, start_time, units = "mins"))

cat("\n")
cat("=======================================================================\n")
cat("  PIPELINE COMPLETE\n")
cat("=======================================================================\n")
cat("\nCompleted:", format(end_time, "%Y-%m-%d %H:%M:%S"), "\n")
cat("Elapsed time:", round(elapsed, 2), "minutes\n\n")

# Summary of results
success_count <- sum(sapply(results, function(x) x$status == "SUCCESS"), na.rm = TRUE)
error_count <- sum(sapply(results, function(x) x$status == "ERROR"), na.rm = TRUE)

cat("Scripts run:", length(scripts), "\n")
cat("  - Successful:", success_count, "\n")
cat("  - Errors:", error_count, "\n\n")

if (error_count > 0) {
  cat("ERRORS ENCOUNTERED:\n")
  for (err in errors) {
    cat("  -", err, "\n")
  }
  cat("\n")
} else {
  cat("✓ All analyses completed successfully!\n\n")
}

# List outputs
cat("Manuscript outputs generated:\n")
cat("  Main text figures:\n")
cat("    - output/figures/Figure1.pdf/png\n")
cat("    - output/figures/Figure2.pdf/png\n")
cat("    - output/figures/Figure3.pdf/png\n")
cat("    - output/figures/Figure4.pdf/png\n")
cat("    - output/figures/Figure5.pdf/png\n")
cat("    - output/figures/Figure6.pdf/png\n\n")

cat("  Supplemental materials:\n")
cat("    - output/figures/supplemental/FigureS1.pdf/png\n")
cat("    - output/tables/TableS1_treatment_effects.csv\n")
cat("    - output/tables/TableS2_species_correlations.csv\n\n")

cat("  Additional results tables:\n")
cat("    - output/tables/*.csv\n")
cat("      (community metrics, PCA scores, species responses, etc.)\n\n")

cat("=======================================================================\n\n")

# Return results invisibly
invisible(results)
