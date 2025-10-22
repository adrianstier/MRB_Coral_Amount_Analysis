# Habitat Quantity Drives Community Assembly and Feedbacks to Coral Performance

**Authors:** Adrian C. Stier, Alex Primo, Joseph Curtis, Craig W. Osenberg
**Manuscript:** Stier et al. (2025) - *In preparation*
**Location:** Moorea, French Polynesia
**Study Period:** December 2019 - May 2021

---

## Overview

This repository contains all data and analysis code to reproduce the results in **Stier et al. (2025)**. We experimentally manipulated coral patch density (1, 3, or 6 *Pocillopora* colonies per patch) and tracked coral-associated fish and invertebrate (CAFI) community assembly and coral physiological responses over 17 months.

### Key Findings

- **CAFI abundance increased 5-fold** from low to high coral density (Field of Dreams pattern)
- **Species richness doubled** across the density gradient
- **Community composition diverged** significantly with coral density (PERMANOVA: p = 0.015)
- **Coral performance declined** at high densities (multivariate PC1: p = 0.020)
- **CAFI community structure predicts coral condition** (p < 0.001)

---

## Repository Organization

This repository is designed for **reviewer-friendly reproducibility**. Each script is self-contained and generates specific manuscript outputs.

```
MRB_Coral_Amount_Analysis/
├── data/                    # Raw experimental data
│   └── MRB Amount/          # CAFI, coral growth, physiology
├── scripts/                 # Analysis scripts (run in order)
│   ├── 01_cafi_abundance_richness.R     → Statistics for abundance/richness
│   ├── 02_community_composition.R        → NMDS, PERMANOVA statistics
│   ├── 03_coral_performance.R            → Coral growth/physiology PCA
│   ├── 04_cafi_coral_integration.R       → CAFI-coral relationship stats
│   ├── 05_generate_publication_figures.R → Publication-quality figures
│   └── run_manuscript_analyses.R         → Master script (runs all)
├── output/
│   ├── figures/             # Manuscript figures (Figure 1-6, S1)
│   └── tables/              # Results tables (Table S1-S2)
├── docs/                    # Documentation
│   ├── DATA_DICTIONARY.md
│   └── ANALYSIS_WORKFLOW.md
└── archive/                 # Exploratory code/outputs
    ├── exploratory_scripts/ # Original development scripts
    ├── exploratory_figures/ # Non-manuscript visualizations
    └── exploratory_tables/  # Intermediate results
```

---

## Quick Start

### Prerequisites

- **R** ≥ 4.0
- **Required packages:** `tidyverse`, `vegan`, `lme4`, `lmerTest`, `MASS`, `emmeans`, `patchwork`, `ggrepel`, `corrplot`

### Installation

```r
# Install required packages
install.packages(c("tidyverse", "vegan", "lme4", "lmerTest", "MASS",
                   "emmeans", "patchwork", "ggrepel", "corrplot"))
```

### Run All Analyses

**Option 1: Master script + publication figures (recommended)**
```r
source("scripts/run_manuscript_analyses.R")       # Run statistical analyses (~40 sec)
source("scripts/05_generate_publication_figures.R")  # Generate publication figures (~30 sec)
```

**Option 2: Individual analysis scripts**
```r
source("scripts/01_cafi_abundance_richness.R")  # Abundance/richness statistics
source("scripts/02_community_composition.R")    # NMDS & PERMANOVA
source("scripts/03_coral_performance.R")        # Coral performance PCA
source("scripts/04_cafi_coral_integration.R")   # CAFI-coral relationships
```

**Note:** Scripts 01-04 generate statistics and basic figures. Script 05 creates publication-quality visualizations with proper formatting, colors, and layouts matching the manuscript.

**Total runtime:** ~5 minutes

---

## Analysis Scripts

Each script is self-contained and performs:
1. Data loading and wrangling
2. Statistical analyses
3. Figure generation
4. Table export

### 01_cafi_abundance_richness.R

**Analyzes:** How coral density affects CAFI abundance and richness
**Methods:**
- Negative binomial GLMs for abundance and richness
- Rarefaction for sample-size-corrected richness
- Bootstrap Field of Dreams null model (10,000 iterations)
- Species-specific deviation analyses

**Outputs:**
- **Figure 1:** Total abundance, observed richness, rarefied richness (boxplots)
- **Figure 2:** Species-specific responses to coral density (scatter plot)
- `community_metrics_by_coral.csv`
- `species_responses_to_coral_density.csv`

**Key Results:**
- Total abundance: χ² = 105.5, p < 0.001
- Observed richness: χ² = 95.2, p < 0.001
- Rarefied richness: F = 4.7, p = 0.019

---

### 02_community_composition.R

**Analyzes:** How coral density affects CAFI community composition
**Methods:**
- Species filtering (≥10 individuals on ≥10 corals)
- Square-root transformation
- NMDS ordination (Gower dissimilarity)
- PERMANOVA with 999 permutations
- PERMDISP (dispersion test)

**Outputs:**
- **Figure 3:** NMDS ordination with 95% confidence ellipses
- `nmds_scores.csv`
- `permanova_results.csv`

**Key Results:**
- PERMANOVA: F = 2.01, R² = 0.17, p = 0.015
- NMDS stress = 0.092
- Significant compositional divergence across treatments

---

### 03_coral_performance.R

**Analyzes:** How coral density affects coral performance
**Methods:**
- Growth: Photogrammetry-based volume change (size-corrected)
- Physiology: Protein, carbohydrate, zooxanthellae density, tissue biomass
- PCA of 5 performance metrics (scaled and centered)
- Mixed-effects models: `metric ~ treatment + (1|reef_id)`
- Type III ANOVA for treatment effects

**Outputs:**
- **Figure 4:** (A) PC1 scores by treatment, (B) PCA loadings
- **Figure S1:** Individual metrics (violin plots, 5 panels)
- **Table S1:** Treatment effects on all metrics (F-statistics, p-values)
- `coral_performance_pca_scores.csv`
- `coral_performance_pca_loadings.csv`

**Key Results:**
- Carbohydrate: F = 10.0, p = 0.007 **
- Multivariate PC1: χ² = 7.84, p = 0.020 *
- PC1 explains 52.5% of variance

---

### 04_cafi_coral_integration.R

**Analyzes:** Feedbacks between CAFI communities and coral performance
**Methods:**
- PCA of CAFI community composition (sqrt-transformed, centered/scaled)
- Mixed model: `Coral PC1 ~ CAFI PC1 + (1|reef_id)`
- Species-level correlations (sqrt-transformed abundance vs. each trait)

**Outputs:**
- **Figure 5:** CAFI PC1 vs. Coral PC1 (scatter with fitted line)
- **Figure 6:** Species correlation heatmap (top 20 species)
- **Table S2:** Species-level correlations with all coral traits
- `cafi_community_pca_scores.csv`
- `cafi_pc1_loadings_top30.csv`

**Key Results:**
- CAFI PC1 → Coral PC1: β = 0.31, p < 0.001
- Top positive species: *Caracanthus maculatus*, *Periclimenes watamuae*
- Top negative species: *Luniella pugil*, *Alpheus diadema*

---

## Data Description

### CAFI Community Data
- **File:** `data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv`
- **Content:** Species-level abundances for all organisms
- **Sampling:** Complete extraction (eugenol anesthesia, 5 min, 100 mg/L)
- **Coverage:** 4,119 individuals, 119 species, 55 coral colonies

### Coral Growth Data
- **Files:**
  - `MRB_2019_200K_mesh_measure.csv` (initial)
  - `MRB_May_2021_200K_mesh_measure.csv` (final)
- **Method:** Underwater photogrammetry (Agisoft Metashape v1.6.2)
- **Metrics:** Volume (cm³), surface area (cm²), max height, interstitial space
- **Scale reference:** Rubik's Cube (5.7 cm edge)

### Coral Physiology Data
- **File:** `data/MRB Amount/1. amount_master_phys_data_v5.csv`
- **Metrics:**
  - Protein (mg/cm²) - BCA assay, BSA standards, 562 nm
  - Carbohydrate (mg/cm²) - Phenol-sulfuric acid, 485 nm
  - Zooxanthellae density (cells/cm²) - Hemocytometer, ≥200 cells
  - Ash-free dry weight (mg/cm²) - 60°C × 24h → 550°C × 5h

See [docs/DATA_DICTIONARY.md](docs/DATA_DICTIONARY.md) for complete variable descriptions.

---

## Statistical Approach

- **Abundance/richness:** Negative binomial GLMs (handles overdispersion)
- **Community composition:** PERMANOVA (999 permutations), NMDS (k=2)
- **Coral performance:** Mixed-effects models (`lme4::lmer`) with reef as random intercept
- **Multivariate:** PCA (centered/scaled), square-root transformations
- **Resampling:** Bootstrap Field of Dreams (10,000 iterations)
- **Significance threshold:** α = 0.05

---

## For Reviewers

### Reproducing Manuscript Results

1. **Clone repository:**
   ```bash
   git clone https://github.com/stier-lab/MRB_Coral_Amount_Analysis.git
   cd MRB_Coral_Amount_Analysis
   ```

2. **Run all analyses:**
   ```r
   source("scripts/run_manuscript_analyses.R")
   ```

3. **Check outputs:**
   - Figures: `output/figures/Figure1-6.pdf` + `supplemental/FigureS1.pdf`
   - Tables: `output/tables/TableS1-S2.csv`

### Navigating the Code

- Each script has **clear section headers** (`# 1. LOAD DATA`, `# 2. ANALYSIS`, etc.)
- **Inline comments** explain all transformations and modeling decisions
- **Results printed to console** during execution for verification
- **No hidden dependencies** - scripts load only what they need

### Exploring Alternative Analyses

- **Exploratory scripts:** `archive/exploratory_scripts/`
  - Original development code with additional analyses
  - Alternative transformations (Hellinger, log, z-score)
  - Network analyses, SLOSS comparisons, sensitivity tests
- **Exploratory outputs:** `archive/exploratory_figures/`, `archive/exploratory_tables/`

---

## Citation

If you use this data or code, please cite:

> Stier, A.C., Primo, A., Curtis, J., & Osenberg, C.W. (2025). Habitat quantity drives community assembly and feedbacks to coral performance in reef systems. *Journal TBD*.

---

## Funding

This work was supported by the National Science Foundation (OCE-1851510 and OCE-1851032).

---

## License

This project is licensed under the MIT License - see the [LICENSE](LICENSE) file for details.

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
