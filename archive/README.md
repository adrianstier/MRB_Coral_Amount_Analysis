# Archive Directory

This directory contains analysis outputs, figures, and tables that were generated during the exploratory and development phases of the analysis but are **not included in the final manuscript**.

## Directory Structure

```
archive/
├── exploratory_figures/    # Preliminary visualizations and diagnostic plots
├── exploratory_tables/     # Intermediate data summaries and model outputs
├── intermediate_outputs/   # Objects, models, and data transformations
└── sensitivity_analyses/   # Alternative models, transformations, or subset analyses
```

## Manuscript Figures (kept in `output/`)

The following figures and tables appear in the final manuscript (Stier et al. 2025) and should remain in the main `output/` directory:

### Main Text Figures
- **Figure 1**: CAFI abundance, species richness, and rarefied richness across treatments
  - Files: `three_panel_community_summary.png`, `community_abundance_plot.png`, `species_richness.png`, `rarefied_richness.png`

- **Figure 2**: Species-specific scaling deviations from Field of Dreams expectation
  - Files: `species_observed_vs_expected.pdf`, `top30_observed_vs_expected_all.pdf`

- **Figure 3**: NMDS ordination showing CAFI composition divergence
  - Files: `NMDS_bray.pdf`, `NMDS_gower.pdf` (from `11.nmds_permanova_cafi.R`)

- **Figure 4**: Coral performance PC1 across treatments
  - Files: `pc1_loadings_and_scores_paired.pdf`, `pca_scores_by_treatment.pdf` (from coral physiology analysis)

- **Figure 5**: CAFI community PC1 predicts coral performance PC1
  - Files: `PCA_commPC1_vs_condPC1_oriented.pdf`, `reef_level_PC1_scatter_by_treatment.pdf`

- **Figure 6**: Species loadings on CAFI PC1 and correlations with coral traits
  - Files: `PC1_loadings_COMMUNITY.pdf`, `species_performance_corr_heatmap_sqrt.pdf`

### Supplementary Materials
- **Figure S1**: Coral trait distributions (violin plots) across treatments
  - Files: `physio_by_treatment.pdf`, `univariate_metric_by_treatment.pdf`

- **Table S1**: Treatment effects on individual coral metrics (univariate ANOVAs)
  - Files: `univariate_anova_treatment_effects.csv`, `treatment_effect_only_anova.csv`

- **Table S2**: CAFI abundance vs. coral traits correlation heatmap
  - Files: `species_performance_corr_heatmap_sqrt_byGroup.pdf`

## What Gets Archived

### Exploratory Figures
Examples of outputs to archive here:
- Alternative ordination methods (PCoA, DCA, CA)
- Multiple distance metric comparisons
- Diagnostic plots (scree plots, residual plots, Q-Q plots)
- Preliminary visualization attempts
- Alternative transformation comparisons (Hellinger, log, sqrt)
- Bootstrap diagnostic plots
- Subsampling sensitivity plots
- Species accumulation curves
- Network analyses
- SLOSS-specific visualizations (if not in main text)

### Exploratory Tables
Examples:
- Full model output tables (not just key results)
- Pairwise comparison tables
- Distribution fitting comparisons
- Alternative model formulations
- Subsample statistics
- Species lists and taxonomic summaries (if not in SI)

### Intermediate Outputs
Examples:
- `.rds` objects (saved models, PCA objects, distance matrices)
- Session info files
- Dropped coral/species lists
- Data cleaning logs
- Transformation comparison outputs

### Sensitivity Analyses
Examples:
- Threshold sensitivity plots
- Rare species inclusion/exclusion comparisons
- Alternative random effect structures
- Variance partitioning outputs
- Subsampling robustness checks

## File Naming Convention

When archiving files, use descriptive names that indicate:
1. **Script source**: Which R script generated it (e.g., `3a_`, `4d_`, `7b_`)
2. **Analysis type**: What kind of output (e.g., `scree`, `residuals`, `bootstrap`)
3. **Date/version** (optional): If iterating on same analysis

Example: `3a_abundance_negative_binomial_diagnostics_2024-10-21.png`

## Rationale

The manuscript focuses on a clear narrative about:
1. Field of Dreams scaling in CAFI abundance and richness
2. Species-specific heterogeneity in responses
3. Community composition shifts
4. Coral performance decline with density
5. CAFI community structure predicting coral condition

Any outputs that don't directly support these core findings should be archived here to:
- Keep the main `output/` directory clean and manuscript-focused
- Preserve exploratory work for future reference
- Maintain reproducibility without clutter
- Document analytical decisions (what was tried but not used)

## Usage

When running analysis scripts:
1. Scripts will generate outputs in `output/figures/` and `output/tables/`
2. Review outputs and identify non-manuscript figures
3. Move exploratory/diagnostic outputs to appropriate `archive/` subdirectory
4. Keep only final manuscript figures in `output/`

## Notes

- Do not delete archived outputs - they document the analytical process
- Consider archiving with git so changes are tracked
- If a figure becomes relevant for revision/SI, move it back to `output/`
- Update this README when archiving large batches of files
