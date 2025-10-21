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
│   ├── cafi/                      # CAFI abundance data
│   ├── coral_growth/              # Photogrammetry measurements
│   ├── coral_physiology/          # Tissue trait data
│   └── metadata/                  # Data dictionaries and README files
├── scripts/                       # Analysis R scripts (numbered in order)
│   ├── 01_taxonomic_coverage.R    # Taxonomic resolution
│   ├── 02_abundance_analysis.R    # CAFI abundance patterns
│   ├── 03_diversity_analysis.R    # Alpha/beta diversity, NMDS
│   ├── 04_coral_growth.R          # Coral growth analysis
│   ├── 05_coral_physiology.R      # Physiological traits
│   ├── 06_cafi_coral_integration.R # Community-performance links
│   ├── 07_community_ordination.R  # CAFI-condition PCA/RDA
│   ├── 08_null_models.R           # Co-occurrence analysis
│   ├── 09_SLOSS.R                 # Single Large vs Several Small
│   └── 10_publication_figures.R   # Final manuscript figures
├── output/
│   ├── figures/                   # Generated figures
│   └── tables/                    # Statistical results
├── docs/
│   ├── methods/                   # Detailed methods
│   └── supplements/               # Supplementary materials
├── README.md                      # This file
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

### 1. Taxonomic Coverage (`01_taxonomic_coverage.R`)
- Taxonomic resolution by group
- Species accumulation curves

### 2. Abundance Patterns (`02_abundance_analysis.R`)
- Total CAFI abundance vs coral number
- Field-of-Dreams vs Propagule Redirection tests
- Species-specific scaling patterns
- Bootstrap null models (10,000 iterations)

### 3. Diversity Analysis (`03_diversity_analysis.R`)
- Alpha diversity (richness, Shannon)
- Rarefied richness
- Beta diversity (Bray-Curtis, Gower)
- NMDS ordination
- PERMANOVA tests

### 4. Coral Growth (`04_coral_growth.R`)
- Size-corrected volume growth
- Mixed-effects models (reef as random effect)
- Treatment comparisons (1 vs 3 vs 6 colonies)

### 5. Coral Physiology (`05_coral_physiology.R`)
- Tissue trait analysis
- PCA of physiological metrics
- Treatment effects on coral condition

### 6. CAFI-Coral Integration (`06_cafi_coral_integration.R`)
- Species-level regressions with coral performance
- Identification of beneficial/harmful taxa
- Mixed-effects models

### 7. Community Ordination (`07_community_ordination.R`)
- Community PCA (PC1_CAFI)
- Condition PCA (PC1_Coral)
- RDA: Condition ~ Community PCoA axes
- Species loadings interpretation

### 8. Null Models (`08_null_models.R`)
- Co-occurrence analysis
- Species association networks

### 9. SLOSS Analysis (`09_SLOSS.R`)
- Single Large vs Several Small comparisons
- Resampling approach (499 iterations)
- Beta diversity partitioning

### 10. Publication Figures (`10_publication_figures.R`)
- Manuscript-ready figure panels
- Combined multi-panel figures
- Export to PDF/PNG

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
