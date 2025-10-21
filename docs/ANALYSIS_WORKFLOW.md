# Analysis Workflow

This document describes the complete analysis pipeline for the MRB Coral Amount project.

## Overview

The analysis is organized into 10 numbered scripts that build sequentially. Each script performs a specific component of the analysis and generates figures and tables.

---

## Script Execution Order

### 1. Taxonomic Coverage (`2.taxonomic-coverage.R`)

**Purpose:** Assess taxonomic resolution and coverage

**Inputs:**
- `data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv`

**Outputs:**
- Taxonomic composition summaries
- Species accumulation curves

**Key Functions:**
- Calculate species counts by taxonomic group
- Assess identification quality

---

### 2. Abundance Analysis (`3a.abundance.R`)

**Purpose:** Test Field-of-Dreams vs Propagule Redirection hypotheses

**Inputs:**
- CAFI abundance data
- Treatment assignments

**Analyses:**
- Total abundance vs coral number (negative binomial GLM)
- Species richness vs coral number (negative binomial GLM)
- Rarefied richness (standardized sampling effort)
- Non-parametric bootstrap (10,000 iterations)
- Species-specific scaling patterns

**Outputs:**
- `output/figures/abundance/` - Scaling relationship plots
- `output/figures/abundance/three_panel_*.png` - Main figure panels
- `output/tables/abundance_models.csv` - Model results

**Key Results:**
- Total abundance scales ~proportionally (428% increase)
- Species richness increases 117%
- Individual species show heterogeneous responses

---

### 3. Diversity Analysis (`4d.diversity.R`)

**Purpose:** Comprehensive diversity metrics and multivariate analysis

**Inputs:**
- CAFI community matrix
- Treatment/reef metadata

**Analyses:**
- **Alpha diversity:** Shannon, Simpson, richness
- **Beta diversity:** Bray-Curtis, Gower, Jaccard
- **Ordination:** NMDS (k=2, stress optimization)
- **Hypothesis testing:** PERMANOVA (999 permutations)
- **Sensitivity analyses:** Subsample sizes, transformation methods

**Outputs:**
- `output/figures/diversity/nmds_*.png` - NMDS ordinations
- `output/figures/diversity/beta_diversity_*.png` - Beta diversity metrics
- `output/tables/permanova_results.csv` - PERMANOVA tables

**Key Results:**
- Significant compositional shift (PERMANOVA: p = 0.015)
- Treatment explains 17% of variation (R² = 0.17)

---

### 4. Fish Community (`5.fishes.R`)

**Purpose:** Fish-specific community analysis

**Inputs:**
- Fish survey data
- CAFI data (fish species only)

**Analyses:**
- Fish abundance and richness
- Fish-specific ordinations
- Damselfish (*Dascyllus*) patterns

**Outputs:**
- `output/figures/fishes/` - Fish community plots

---

### 5. Coral Growth (`6a.Coral.R`)

**Purpose:** Analyze coral growth and morphology

**Inputs:**
- `data/MRB Amount/coral_growth_surface_area_change.csv`
- Photogrammetry measurements (initial and final)

**Analyses:**
- Size-corrected volume growth
- Mixed-effects ANCOVA:
  ```r
  lmer(log(final_volume) ~ log(initial_volume) + treatment + (1|reef))
  ```
- Allometric scaling (initial vs final size)

**Outputs:**
- `output/figures/coral/growth_by_treatment.png`
- `output/tables/growth_models.csv`

**Key Results:**
- Growth declines with coral density
- No treatment × size interaction (common allometric slope)

---

### 6. Coral Physiology (`9.coral-physio.R`)

**Purpose:** Coral tissue trait analysis

**Inputs:**
- `data/MRB Amount/1. amount_master_phys_data_v5.csv`

**Analyses:**
- Univariate tests (protein, carb, zoox, AFDM)
- PCA of physiological metrics (PC1_Coral)
- Treatment effects on PC1_Coral
- Correlation with growth

**Outputs:**
- `output/figures/coral/physio/physio_by_treatment.png`
- `output/figures/coral/physio/pca_scores.png`
- `output/tables/physio_models.csv`

**Key Results:**
- PC1_Coral captures 52.5% of variance
- Significant treatment effect (χ² = 7.84, p = 0.020)

---

### 7. CAFI-Coral Integration (`7b.coral-caffi.R`)

**Purpose:** Link CAFI communities to coral performance

**Inputs:**
- CAFI abundance matrix
- Coral growth metrics
- Coral physiology metrics

**Analyses:**
- Species-level regressions:
  ```r
  lmer(coral_performance ~ species_abundance + (1|reef))
  ```
- Identify beneficial/harmful taxa
- Community-level effects

**Outputs:**
- `output/figures/combined/species_coral_relationships.pdf`
- `output/tables/species_effects.csv`

**Key Species:**
- **Beneficial:** *Caracanthus maculatus* (+), *Periclimenes watamuae* (+)
- **Harmful:** *Luniella pugil* (-), *Alpheus diadema* (-)

---

### 8. Community-Condition Ordination (`9coral-cafi-condition.R`)

**Purpose:** Integrated multivariate analysis

**Inputs:**
- CAFI community matrix (Hellinger-transformed)
- Coral condition metrics (growth + physiology)

**Analyses:**
- **Community PCA:** Summarize CAFI composition (PC1_CAFI)
- **Condition PCA:** Summarize coral performance (PC1_Coral)
- **PCoA:** Community Bray-Curtis distances
- **RDA:** Condition ~ Community PCoA axes
- **Mixed model:**
  ```r
  lmer(PC1_Coral ~ PC1_CAFI + (1|reef))
  ```

**Outputs:**
- `output/figures/combined/PC1_scatter.png`
- `output/figures/combined/loadings_panel.png`
- `output/figures/combined/Final_3panel.png`

**Key Results:**
- PC1_CAFI significantly predicts PC1_Coral (p < 0.001)
- RDA explains 11.6% of condition variance (adjusted R²)

---

### 9. Null Models (`8.null-models.R`)

**Purpose:** Test for non-random species co-occurrence

**Inputs:**
- CAFI presence-absence matrix

**Analyses:**
- Co-occurrence analysis (C-score, checkerboard units)
- Species association networks
- Null model permutations

**Outputs:**
- `output/figures/networks/` - Co-occurrence networks
- `output/tables/null_model_results.csv`

---

### 10. SLOSS Analysis (`12.SLOSS.R`)

**Purpose:** Single Large vs Several Small diversity comparison

**Inputs:**
- CAFI community data
- Reef structure

**Analyses:**
- Resampling approach (499 iterations per k)
- Compare pooled diversity:
  - **SL:** k corals from 1 reef
  - **SS:** k corals from k different reefs
- Beta diversity partitioning (Sørensen, Bray-Curtis)

**Outputs:**
- `output/figures/diversity/SLOSS_*.png`
- `output/tables/SLOSS_results.csv`

**Key Results:**
- SLOSS patterns depend on k (number of corals sampled)
- Beta diversity components vary by sampling design

---

## Publication Figures (`generate_publication_figures.R`)

**Purpose:** Create final manuscript-ready figures

**Outputs:**
- Figure 1: Abundance and richness scaling
- Figure 2: Species-specific responses
- Figure 3: NMDS ordination and species shifts
- Figure 4: Coral performance PCA
- Figure 5: CAFI-coral integration
- Figure 6: Key species effects

---

## Computational Requirements

### Time Estimates
- Scripts 1-7: ~5-10 minutes each
- Script 4 (diversity): ~20-30 minutes (PERMANOVA permutations)
- Script 12 (SLOSS): ~15-20 minutes (bootstrap iterations)

### Memory
- Most scripts: <2 GB RAM
- Large permutation tests: 4-8 GB RAM recommended

### Parallelization
Some scripts support parallel processing via `future` package:
```r
plan(multisession, workers = 4)  # Use 4 cores
```

---

## Troubleshooting

### Common Issues

1. **Package not found**
   - Run `scripts/1.libraries.R` to install all dependencies

2. **File path errors**
   - Ensure you're using `here::here()` for all file paths
   - Check that data files are in correct locations

3. **Memory errors**
   - Reduce permutation iterations
   - Run scripts individually instead of batch

4. **Different results from published values**
   - Check R version and package versions
   - Verify random seed is set correctly
   - Some minor differences expected due to floating-point arithmetic

---

## Session Info

Record R session information for reproducibility:
```r
sessionInfo()
writeLines(capture.output(sessionInfo()), "output/sessionInfo.txt")
```

---

## Contact

Questions about the workflow? Contact Adrian Stier at astier@ucsb.edu
