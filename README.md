# Habitat Quantity Drives Community Assembly and Feedbacks to Coral Performance

**Authors:** Adrian C. Stier, Alex Primo, Joseph Curtis, Craig W. Osenberg
**Manuscript:** Stier et al. (2025) - *In preparation*
**Location:** Moorea, French Polynesia
**Study Period:** December 2019 - May 2021

---

## Overview

This repository contains all data and analysis code for the experimental study examining how coral colony density affects coral-associated fish and invertebrate (CAFI) communities and coral performance. We manipulated coral patch density (1, 3, or 6 Pocillopora colonies per patch) and tracked community assembly and coral physiological responses over 17 months.

### Key Findings

- **CAFI abundance increased 5-fold** from low to high coral density
- **Species richness doubled** across the density gradient
- **Coral performance declined** at high densities
- **CAFI community composition predicts** coral condition

---

## Repository Structure

```
MRB_Coral_Amount_Analysis/
├── data/                          # Raw data files
│   └── MRB Amount/                # All experimental data
├── scripts/                       # Analysis R scripts (numbered in order)
│   ├── 1.libraries.R              # Package loading
│   ├── 2.taxonomic-coverage.R     # Taxonomic resolution
│   ├── 3a.abundance.R             # CAFI abundance patterns
│   ├── 4d.diversity.R             # Alpha/beta diversity, NMDS
│   ├── 5.fishes.R                 # Fish-specific analyses
│   ├── 6a.Coral.R                 # Coral growth analysis
│   ├── 7b.coral-caffi.R           # CAFI-coral integration
│   ├── 8.null-models.R            # Co-occurrence analysis
│   ├── 9.coral-physio.R           # Physiological traits
│   ├── 9coral-cafi-condition.R    # CAFI-condition PCA/RDA
│   ├── 11.nmds_permanova_cafi.R   # NMDS and PERMANOVA
│   ├── 12.SLOSS.R                 # Single Large vs Several Small
│   ├── generate_publication_figures.R # Final manuscript figures
│   └── run_all_analyses.R         # Master script to run all
├── output/
│   ├── figures/                   # Manuscript figures ONLY
│   └── tables/                    # Manuscript tables ONLY
├── archive/                       # Non-manuscript outputs (see archive/README.md)
│   ├── exploratory_figures/       # Preliminary visualizations
│   ├── exploratory_tables/        # Intermediate summaries
│   ├── intermediate_outputs/      # Saved objects and models
│   └── sensitivity_analyses/      # Alternative model formulations
├── docs/
│   ├── DATA_DICTIONARY.md         # Variable descriptions
│   └── ANALYSIS_WORKFLOW.md       # Step-by-step pipeline
├── README.md                      # This file
├── SETUP.md                       # Installation instructions
├── CONTRIBUTING.md                # Contribution guidelines
├── LICENSE                        # MIT License
└── .gitignore                     # Git ignore rules

```

---

## Quick Start

### Prerequisites

- R version ≥ 4.0
- Required R packages (install with `install.packages()`):
  - Data manipulation: `tidyverse`, `here`, `readxl`
  - Statistics: `lme4`, `lmerTest`, `vegan`, `ape`
  - Visualization: `ggplot2`, `patchwork`, `ggrepel`, `GGally`

### Running Analyses

```bash
# Clone the repository
git clone https://github.com/stier-lab/MRB_Coral_Amount_Analysis.git
cd MRB_Coral_Amount_Analysis

# Run analyses in order
Rscript scripts/01_taxonomic_coverage.R
Rscript scripts/02_abundance_analysis.R
Rscript scripts/03_diversity_analysis.R
# ... continue with remaining scripts
```

Or run all analyses:
```r
# In R console
source("scripts/run_all_analyses.R")
```

---

## Data Description

### CAFI Community Data
- **File:** `data/cafi/mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv`
- **Content:** Species-level abundances for all coral-associated organisms
- **Sampling:** Complete extraction method (eugenol anesthesia)
- **Coverage:** 4,119 individual organisms, 119 species

### Coral Growth Data
- **File:** `data/coral_growth/coral_growth_surface_area_change.csv`
- **Method:** Underwater photogrammetry (Agisoft Metashape)
- **Metrics:** Volume, surface area, max height, interstitial space

### Coral Physiology Data
- **File:** `data/coral_physiology/amount_master_phys_data_v5.csv`
- **Metrics:**
  - Protein content (mg/cm²)
  - Carbohydrate content (mg/cm²)
  - Symbiodiniaceae density (cells/cm²)
  - Ash-free dry weight (mg/cm²)

---

## Analysis Pipeline

### 1. Libraries (`1.libraries.R`)
- Load all required R packages
- Set global plotting themes

### 2. Taxonomic Coverage (`2.taxonomic-coverage.R`)
- Taxonomic resolution by group
- Species accumulation curves

### 3. Abundance Patterns (`3a.abundance.R`)
- Total CAFI abundance vs coral number
- Field-of-Dreams vs Propagule Redirection tests
- Species-specific scaling patterns
- Bootstrap null models (10,000 iterations)
- **Generates:** Figure 1, Figure 2

### 4. Diversity Analysis (`4d.diversity.R`)
- Alpha diversity (richness, Shannon)
- Rarefied richness
- Beta diversity (Bray-Curtis, Gower)
- NMDS ordination
- PERMANOVA tests
- **Generates:** Figure 3

### 5. Fish-Specific Analyses (`5.fishes.R`)
- Damselfish abundance patterns
- Fish community structure

### 6. Coral Growth (`6a.Coral.R`)
- Size-corrected volume growth
- Mixed-effects models (reef as random effect)
- Treatment comparisons (1 vs 3 vs 6 colonies)

### 7. CAFI-Coral Integration (`7b.coral-caffi.R`)
- Species-level regressions with coral performance
- Identification of beneficial/harmful taxa
- Mixed-effects models
- **Generates:** Table S2 (correlation heatmap)

### 8. Null Models (`8.null-models.R`)
- Co-occurrence analysis
- Species association networks

### 9. Coral Physiology (`9.coral-physio.R`)
- Tissue trait analysis
- PCA of physiological metrics
- Treatment effects on coral condition
- **Generates:** Figure 4, Figure S1, Table S1

### 10. Community-Condition Integration (`9coral-cafi-condition.R`)
- Community PCA (PC1_CAFI)
- Condition PCA (PC1_Coral)
- Mixed-effects model: PC1_Coral ~ PC1_CAFI
- Species loadings interpretation
- **Generates:** Figure 5, Figure 6

### 11. NMDS and PERMANOVA (`11.nmds_permanova_cafi.R`)
- Multiple distance metrics
- PERMANOVA tests
- Bootstrap confidence intervals

### 12. SLOSS Analysis (`12.SLOSS.R`)
- Single Large vs Several Small comparisons
- Resampling approach (4,990 iterations)
- Beta diversity partitioning

### 13. Publication Figures (`generate_publication_figures.R`)
- Final manuscript-ready figure panels
- Combined multi-panel figures
- Export to PDF/PNG

**Note:** See [docs/ANALYSIS_WORKFLOW.md](docs/ANALYSIS_WORKFLOW.md) for detailed step-by-step instructions.

---

## Key Results

### Community-Scale Responses
- **Total abundance:** 428% increase (1-coral → 6-coral)
- **Species richness:** 117% increase
- **Rarefied richness:** 19% increase (p = 0.019)
- **PERMANOVA:** Significant compositional shift (F₂,₂₀ = 2.01, p = 0.015)

### Coral Performance
- **Multivariate coral condition** declined with coral density (χ² = 7.84, p = 0.020)
- **PC1_Coral** captured 52.5% of performance variance
- **Community PC1_CAFI** significantly predicted **Performance PC1_Coral** (p < 0.001)

### Species-Specific Effects
**Beneficial taxa (positive associations with coral performance):**
- *Caracanthus maculatus* (crab) - strongest positive
- *Periclimenes watamuae* (shrimp)
- *Dascyllus flavicaudus* (fish)

**Harmful taxa (negative associations):**
- *Luniella pugil* (crab) - strongest negative
- *Alpheus diadema* (shrimp)

---

## Statistical Approach

- **Mixed-effects models:** `lme4::lmer()` with reef as random intercept
- **Community analysis:** `vegan` package (NMDS, PERMANOVA, RDA)
- **Ordination:** PCA/PCoA with Hellinger transformation
- **Resampling:** Non-parametric bootstrap (10,000 iterations)
- **Significance threshold:** α = 0.05
- **Multiple comparisons:** Not adjusted (exploratory analysis)

---

## Output Organization

### Manuscript Outputs (`output/`)
The `output/figures/` and `output/tables/` directories contain **only** figures and tables that appear in the final manuscript (main text + supplementary materials). This keeps the published outputs clean and easy to locate.

### Archived Outputs (`archive/`)
All exploratory analyses, diagnostic plots, intermediate outputs, and sensitivity analyses are stored in `archive/` with subdirectories:
- `exploratory_figures/` - Preliminary visualizations and alternative ordinations
- `exploratory_tables/` - Full model outputs and intermediate summaries
- `intermediate_outputs/` - Saved R objects (.rds), session info, data cleaning logs
- `sensitivity_analyses/` - Alternative transformations, thresholds, model formulations

See [archive/README.md](archive/README.md) for detailed documentation of what should be archived vs. kept in main output directories.

---

## Citation

If you use this data or code, please cite:

> Stier, A.C., Primo, A., Curtis, J., & Osenberg, C.W. (2025). Habitat quantity drives community assembly and feedbacks to coral performance in reef systems. *Journal TBD*.

---

## Funding

This work was supported by the National Science Foundation (OCE-1851510 and OCE-1851032).

---

## License

This project is licensed under the MIT License - see the LICENSE file for details.

---

## Contact

**Adrian C. Stier**
Department of Ecology, Evolution, and Marine Biology
University of California Santa Barbara
Email: astier@ucsb.edu
ORCID: [0000-0002-4704-4145](https://orcid.org/0000-0002-4704-4145)

---

## Acknowledgments

We thank the staff of the UC Berkeley Gump Research Station for logistical support, and the territorial government of French Polynesia for research permits. This research was conducted under permits issued by the Délégation à la Recherche and the Haut-commissariat de la République en Polynésie Française.
