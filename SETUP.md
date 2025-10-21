# Setup Guide

This guide will help you set up the MRB Coral Amount Analysis project on your local machine.

## Prerequisites

### Required Software

1. **R** (version ≥ 4.0)
   - Download from: https://cran.r-project.org/
   - Recommended: R 4.3 or later

2. **RStudio** (recommended but not required)
   - Download from: https://posit.co/download/rstudio-desktop/

3. **Git** (for version control)
   - Download from: https://git-scm.com/downloads

---

## Installation

### 1. Clone the Repository

```bash
# Via HTTPS
git clone https://github.com/stier-lab/MRB_Coral_Amount_Analysis.git

# Or via SSH (if you have SSH keys set up)
git clone git@github.com:stier-lab/MRB_Coral_Amount_Analysis.git

# Navigate to the project directory
cd MRB_Coral_Amount_Analysis
```

### 2. Install R Packages

Open R or RStudio and run:

```r
# Set working directory to project root
setwd("path/to/MRB_Coral_Amount_Analysis")

# Install required packages
source("scripts/1.libraries.R")
```

This will install all required packages automatically.

**Manual installation (if needed):**

```r
# Core packages
install.packages(c(
  # Data manipulation
  "tidyverse",   # ggplot2, dplyr, tidyr, readr, etc.
  "here",        # Reproducible file paths
  "readxl",      # Read Excel files

  # Statistics
  "lme4",        # Mixed-effects models
  "lmerTest",    # Tests for lmer models
  "vegan",       # Community ecology
  "ape",         # Phylogenetics and PCoA
  "broom",       # Tidy model outputs

  # Visualization
  "ggrepel",     # Non-overlapping text labels
  "patchwork",   # Multi-panel figures
  "GGally",      # Extended ggplot2
  "ggpubr",      # Publication-ready plots
  "viridis",     # Color scales

  # Utilities
  "cli",         # Command-line interface elements
  "glue"         # String interpolation
))
```

---

## Project Structure

After cloning, your directory should look like:

```
MRB_Coral_Amount_Analysis/
├── README.md                      # Project overview
├── SETUP.md                       # This file
├── CONTRIBUTING.md                # Contribution guidelines
├── LICENSE                        # MIT License
├── data/
│   └── MRB Amount/               # Raw data files
│       ├── 1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv
│       ├── coral_growth_surface_area_change.csv
│       ├── 1. amount_master_phys_data_v5.csv
│       └── README_*.xlsx         # Metadata files
├── scripts/
│   ├── 1.libraries.R             # Package installation
│   ├── 2.taxonomic-coverage.R    # Script 1
│   ├── 3a.abundance.R            # Script 2
│   ├── ...                       # Additional scripts
│   └── run_all_analyses.R        # Master script
├── output/
│   ├── figures/                  # Generated figures (created by scripts)
│   └── tables/                   # Statistical results (created by scripts)
└── docs/
    ├── DATA_DICTIONARY.md        # Variable descriptions
    └── ANALYSIS_WORKFLOW.md      # Analysis pipeline details
```

---

## Running Analyses

### Option 1: Run Individual Scripts

Execute scripts in numerical order:

```r
# In R or RStudio
library(here)

# Run each script
source(here("scripts", "2.taxonomic-coverage.R"))
source(here("scripts", "3a.abundance.R"))
source(here("scripts", "4d.diversity.R"))
# ... etc.
```

### Option 2: Run All Analyses at Once

```r
# Execute the master script
source(here("scripts", "run_all_analyses.R"))
```

This will:
- Run all scripts in order
- Generate all figures and tables
- Create a log file in `output/`

### Option 3: Command Line

```bash
# Run individual script
Rscript scripts/3a.abundance.R

# Run all analyses
Rscript scripts/run_all_analyses.R
```

---

## Expected Outputs

After running analyses, you should see:

```
output/
├── figures/
│   ├── abundance/           # Abundance scaling plots
│   ├── diversity/           # NMDS, beta diversity
│   ├── coral/              # Growth and physiology
│   ├── combined/           # Integrated analyses
│   └── publication/        # Final manuscript figures
└── tables/
    ├── abundance_models.csv
    ├── permanova_results.csv
    ├── species_effects.csv
    └── ...
```

---

## Troubleshooting

### Package Installation Issues

**Problem:** Package installation fails

**Solutions:**
```r
# Update R packages
update.packages(ask = FALSE)

# Install from source if binary fails
install.packages("package_name", type = "source")

# On Mac: Install XCode command line tools
# In Terminal:
xcode-select --install
```

### Path Issues

**Problem:** "File not found" errors

**Solutions:**
```r
# Verify you're in the project directory
getwd()

# Should show: "/path/to/MRB_Coral_Amount_Analysis"

# If not, set it:
setwd("/path/to/MRB_Coral_Amount_Analysis")

# Or use RStudio Projects (recommended)
# File → Open Project → Select MRB_Coral_Amount_Analysis.Rproj
```

### Memory Errors

**Problem:** R runs out of memory during analysis

**Solutions:**
```r
# Increase memory limit (Windows)
memory.limit(size = 16000)  # 16 GB

# Run scripts individually instead of all at once
# Clear workspace between scripts
rm(list = ls())
gc()  # Garbage collection
```

### Different Results

**Problem:** Results differ slightly from published values

**Possible causes:**
- Different R version or package versions
- Random number generation (check `set.seed()`)
- Floating-point arithmetic differences between systems

**Check your environment:**
```r
sessionInfo()
```

Compare to published session info (available in manuscript supplements).

---

## Verification

To verify your setup is working:

```r
# Test that key data files load
library(here)
library(readr)

# Load CAFI data
cafi <- read_csv(here("data", "MRB Amount", "1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv"))
nrow(cafi)  # Should be 4119

# Load growth data
growth <- read_csv(here("data", "MRB Amount", "coral_growth_surface_area_change.csv"))
nrow(growth)  # Should be 54

# Load physiology data
physio <- read_csv(here("data", "MRB Amount", "1. amount_master_phys_data_v5.csv"))
nrow(physio)  # Should be 53

cat("✓ Setup successful! All data files loaded correctly.\n")
```

---

## Computational Resources

### Recommended Specifications

- **RAM:** 8 GB minimum, 16 GB recommended
- **Storage:** 2 GB for data and outputs
- **CPU:** Any modern processor (scripts are not parallelized by default)

### Estimated Run Times

| Script | Time (approx) |
|--------|---------------|
| 2.taxonomic-coverage | 1-2 min |
| 3a.abundance | 5-10 min |
| 4d.diversity | 20-30 min |
| 5.fishes | 2-5 min |
| 6a.Coral | 2-3 min |
| 7b.coral-caffi | 10-15 min |
| 8.null-models | 5-10 min |
| 9.coral-physio | 5-10 min |
| 9coral-cafi-condition | 3-5 min |
| 11.nmds_permanova | 10-15 min |
| 12.SLOSS | 15-20 min |

**Total:** ~1.5-2 hours for complete pipeline

---

## Next Steps

Once setup is complete:

1. Review `docs/DATA_DICTIONARY.md` to understand the data structure
2. Review `docs/ANALYSIS_WORKFLOW.md` for analysis details
3. Run `scripts/run_all_analyses.R` to reproduce all results
4. Explore outputs in `output/figures/` and `output/tables/`

---

## Getting Help

If you encounter issues:

1. Check the [Issues](https://github.com/stier-lab/MRB_Coral_Amount_Analysis/issues) page
2. Review `CONTRIBUTING.md` for contribution guidelines
3. Contact Adrian Stier: astier@ucsb.edu

---

## Additional Resources

- **R for Data Science:** https://r4ds.had.co.nz/
- **vegan Tutorial:** https://cran.r-project.org/web/packages/vegan/vignettes/intro-vegan.pdf
- **Mixed Models in R:** https://bbolker.github.io/mixedmodels-misc/glmmFAQ.html
- **ggplot2 Documentation:** https://ggplot2.tidyverse.org/

---

Happy analyzing! 🐠🪸
