#!/usr/bin/env Rscript
# ==============================================================================
# Master Script: Run all MRB analyses in sequence
# Author: Adrian C. Stier
# Purpose: Execute complete analysis pipeline for manuscript
# ==============================================================================

library(here)

# Set up logging
log_file <- here("output", paste0("analysis_log_", Sys.Date(), ".txt"))
sink(log_file, split = TRUE)

cat("=======================================================================\n")
cat("MRB Coral Amount Analysis Pipeline\n")
cat("Started:", as.character(Sys.time()), "\n")
cat("=======================================================================\n\n")

# Define script execution order
scripts <- c(
  "1.libraries.R",
  "2.taxonomic-coverage.R",
  "3a.abundance.R",
  "4d.diversity.R",
  "5.fishes.R",
  "6a.Coral.R",
  "7b.coral-caffi.R",
  "8.null-models.R",
  "9.coral-physio.R",
  "9coral-cafi-condition.R",
  "11.nmds_permanova_cafi.R",
  "12.SLOSS.R",
  "generate_publication_figures.R"
)

# Run each script
for (script in scripts) {
  cat("\n")
  cat("-----------------------------------------------------------------------\n")
  cat("Running:", script, "\n")
  cat("-----------------------------------------------------------------------\n")

  script_path <- here("scripts", script)

  if (!file.exists(script_path)) {
    cat("WARNING: Script not found:", script_path, "\n")
    next
  }

  tryCatch({
    source(script_path, echo = FALSE)
    cat("✓ Completed:", script, "\n")
  }, error = function(e) {
    cat("✗ ERROR in", script, ":", e$message, "\n")
  })
}

cat("\n")
cat("=======================================================================\n")
cat("Analysis Pipeline Complete\n")
cat("Finished:", as.character(Sys.time()), "\n")
cat("=======================================================================\n")

sink()

cat("Log saved to:", log_file, "\n")
