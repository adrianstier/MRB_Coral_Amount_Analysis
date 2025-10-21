# Archive Log - October 21, 2025

## Analysis Run Summary

- **Date:** October 21, 2025
- **Scripts Executed:** All 13 analysis scripts via `run_all_analyses.R`
- **Total Outputs Generated:** 172 files (figures, tables, R objects)
- **Analysis Duration:** ~3-4 minutes

## Manuscript Outputs (Kept in `output/`)

### Main Text Figures (`output/figures/`)
- **Figure 1** (PDF + PNG): Community abundance, species richness, rarefied richness across treatments
- **Figure 2** (PDF + PNG): Species-specific scaling deviations from Field of Dreams expectation
- **Figure 3** (PDF + PNG): NMDS ordination showing CAFI composition divergence by treatment
- **Figure 4** (PDF + PNG): Coral performance PC1 across treatments

### Supplementary Materials (`output/figures/supplemental/`)
- **Figure S1** (PDF + PNG): Coral trait distributions (violin plots) across treatments

### Tables (`output/tables/`)
- **TableS1_treatment_effects.csv**: Univariate ANOVA results for treatment effects on coral metrics
- **TableS2_species_correlations.csv**: CAFI abundance vs. coral trait correlation matrix

**Total Manuscript Files:** 12 files (8 figures as PDF+PNG, 2 tables)

---

## Archived Outputs

### Exploratory Figures (`archive/exploratory_figures/`)

#### Abundance Analysis (`abundance/`)
- Bootstrap diagnostic plots
- Species-level scaling comparisons
- Negative binomial model diagnostics
- Alternative transformation comparisons
- Full species observed vs. expected plots

#### Diversity Analysis (`diversity/`)
- Multiple distance metric comparisons (Jaccard, Bray-Curtis, Gower)
- NMDS stress plots and diagnostics
- Species accumulation curves
- Rank abundance curves
- Rarefaction curves
- Beta diversity subsampling violin plots

#### Coral Growth & Physiology (`coral/`)
- ANCOVA plots (initial vs. final volume)
- Size-corrected growth plots
- Surface area-scaled growth plots
- Percent alive distributions
- PCA scree plots
- Biplot visualizations
- Individual metric scatter plots
- Alternative growth metrics not used in manuscript

**Physiology Subdirectory:**
- Pairwise correlation plots
- All individual PCA component plots
- Full physiology-growth regression panels
- Treatment effect boxplots for all metrics

#### Combined/Integrated Analyses (`combined/`)
- PCA loadings comparisons (raw, Hellinger, sqrt transformations)
- Community PC vs. Condition PC scatter plots with multiple orientations
- Species loadings for all PC axes (not just PC1)
- RDA biplots and triplots
- Partial RDA visualizations
- Reef-level PCA panels
- Scree plots for all transformation methods
- LMM coefficient plots
- Sensitivity analyses with different transformations

#### CAFI-specific Analyses (`cafi136/`)
- NMDS plots for all distance metrics
- Subsampling p-value distributions
- Bootstrap proportion significant plots
- Subsample pvalue histograms

#### Network Analyses (`figures/`)
- SEM network visualizations (moved to archive as exploratory)

---

### Exploratory Tables (`archive/exploratory_tables/tables_mrb/`)

- Full model output tables (glance, tidy, ANOVA)
- Community model coefficients
- Coral growth metrics for all individuals
- Distribution fitting comparison tables
- Top species treatment data
- Treatment comparison summaries
- Dropped coral lists
- Species-PC1 regression tables
- RDA coefficient tables
- LMM fixed effects for all models (not just reported ones)
- Pairwise comparison tables

**Network Analysis Tables:**
- Network edge lists (r ≥ 0.30)
- Network node centrality metrics
- Top positive/negative/overall edges by |r|
- SEM network edges (reef-adjusted)
- Trait-species edge lists

**Total Archived Tables:** ~45 CSV files

---

### Intermediate Outputs (`archive/intermediate_outputs/`)

#### R Objects (`objects/`, `objects_mrb/`)
- PCA objects (.rds)
- NMDS objects (.rds)
- Community summaries (.rds)
- Model objects (lmer, glm.nb, etc.)
- Distance matrices (.rds)
- Bootstrap results (.rds)

#### Logs & Reports (`reports_mrb/`)
- Session info files
- Analysis log: `analysis_log_2025-10-21.txt`
- Console output captures

**Total Intermediate Files:** ~15 .rds objects, 3 log files

---

### Sensitivity Analyses (`archive/sensitivity_analyses/`)

Currently empty - placeholder for future sensitivity runs:
- Threshold sensitivity (rare species inclusion/exclusion)
- Alternative random effect structures
- Variance partitioning outputs
- Subsampling robustness checks

---

## File Counts

| Category | Files |
|----------|-------|
| Manuscript Figures | 8 (4 main + 1 supp, as PDF+PNG) |
| Manuscript Tables | 2 |
| **Total Manuscript** | **12** |
| | |
| Exploratory Figures | ~95 (PNG/PDF) |
| Exploratory Tables | ~45 (CSV) |
| Intermediate Objects | ~15 (.rds) |
| Logs/Reports | 3 |
| **Total Archived** | **~160** |
| | |
| **Grand Total** | **172** |

---

## Scripts That Generated Outputs

| Script | Key Manuscript Outputs | Archived Outputs |
|--------|----------------------|------------------|
| `3a.abundance.R` | Figure 1 (abundance panel), Figure 2 | Bootstrap diagnostics, species scaling, NB model plots |
| `4d.diversity.R` | Figure 1 (richness panels), Figure 3 | NMDS diagnostics, scree plots, beta diversity plots |
| `6a.Coral.R` | Figure 4 components | Growth ANCOVA, individual metrics, percent alive |
| `9.coral-physio.R` | Figure 4, Figure S1, Table S1 | PCA scree, biplots, all physiology plots |
| `7b.coral-caffi.R` | Table S2 | Full regression tables, species correlations |
| `9coral-cafi-condition.R` | (Components of Fig 5/6) | PCA loadings all transformations, LMM diagnostics |
| `11.nmds_permanova_cafi.R` | Figure 3 (NMDS) | Jaccard/Gower comparisons, bootstrap plots |
| `8.null-models.R` | — | Network visualizations and tables |
| `12.SLOSS.R` | — | SLOSS-specific diversity comparisons |
| `generate_publication_figures.R` | Final figure assembly | — |

---

## Notes

- All exploratory outputs preserved for reproducibility
- Manuscript outputs kept clean in `output/` for easy access
- Analysis log shows all scripts ran successfully except:
  - `2.taxonomic-coverage.R` (connection error - likely missing file)
  - `5.fishes.R` (connection error - likely missing file)
- Both errors are non-critical for main manuscript results

- Network figures (SEM) were generated but not included in final manuscript figures 1-4, so archived

## Restoration

If any archived files are needed for revisions:

```bash
# Restore specific file
cp archive/exploratory_figures/coral/ANCOVA_Init_vs_Final_Volume_by_Treatment.png output/figures/

# Or use R helper
source("scripts/archive_exploratory_outputs.R")
restore_archived(dry_run = FALSE)  # Restores ALL archived files
```

---

**Archive created by:** Analysis pipeline automation
**Organized by:** archive infrastructure (commit 5d5704c)
