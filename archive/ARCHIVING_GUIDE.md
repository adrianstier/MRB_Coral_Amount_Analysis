# Quick Guide to Archiving Outputs

## When to Archive

After running analyses, your `output/` directory may contain many exploratory figures and tables. To keep the repository clean and focused on manuscript outputs:

1. **Run all analyses** (or individual scripts)
2. **Review outputs** in `output/figures/` and `output/tables/`
3. **Archive non-manuscript files** using the helper script
4. **Commit the archived files** to preserve your analytical decisions

## How to Archive

### Option 1: Automated (Recommended)

```r
# Load the helper script
source("scripts/archive_exploratory_outputs.R")

# Preview what would be archived (safe - no changes made)
archive_exploratory(dry_run = TRUE)

# Review the output, then execute
archive_exploratory(dry_run = FALSE)
```

### Option 2: Manual

Move files manually based on whether they appear in the manuscript:

```bash
# Example: Move exploratory NMDS plots
mv output/figures/NMDS_jaccard.pdf archive/exploratory_figures/

# Example: Move sensitivity analysis
mv output/figures/sensitivity/lmm_threshold_metrics.pdf archive/sensitivity_analyses/

# Example: Move intermediate R objects
mv output/objects/*.rds archive/intermediate_outputs/
```

## What Gets Archived vs. Kept

### ✅ KEEP in `output/` (Manuscript Figures/Tables)

**Main Text Figures:**
- Figure 1: `three_panel_community_summary.png`, abundance/richness plots
- Figure 2: `species_observed_vs_expected.pdf`, `top30_observed_vs_expected_all.pdf`
- Figure 3: `NMDS_bray.pdf`, `NMDS_gower.pdf`
- Figure 4: `pc1_loadings_and_scores_paired.pdf`, `pca_scores_by_treatment.pdf`
- Figure 5: `PCA_commPC1_vs_condPC1_oriented.pdf`
- Figure 6: `PC1_loadings_COMMUNITY.pdf`, `species_performance_corr_heatmap_sqrt.pdf`

**Supplementary Materials:**
- Figure S1: `physio_by_treatment.pdf`, `univariate_metric_by_treatment.pdf`
- Table S1: `univariate_anova_treatment_effects.csv`
- Table S2: `species_performance_corr_heatmap_sqrt_byGroup.pdf`

### 📦 ARCHIVE (Non-Manuscript Outputs)

**Exploratory Figures (`exploratory_figures/`):**
- Alternative distance metrics (Jaccard NMDS if only Bray used in manuscript)
- Scree plots
- Multiple PCA orientations
- Bootstrap diagnostic plots
- Preliminary versions of figures
- Alternative transformations (Hellinger, raw, sqrt comparisons)

**Exploratory Tables (`exploratory_tables/`):**
- Full model outputs (glance, tidy, anova tables)
- Pairwise comparisons not shown in manuscript
- Species lists and taxonomic summaries
- Distribution fitting comparisons
- Subsample statistics

**Intermediate Outputs (`intermediate_outputs/`):**
- `.rds` files (saved models, PCA objects, distance matrices)
- `sessionInfo.txt` files
- Dropped coral/species logs
- Data cleaning records

**Sensitivity Analyses (`sensitivity_analyses/`):**
- Threshold sensitivity plots
- Rare species inclusion/exclusion tests
- Alternative random effect structures
- Variance partitioning
- Subsampling robustness checks

## Restoring Archived Files

If you need to bring archived files back to `output/` (e.g., for revision):

```r
source("scripts/archive_exploratory_outputs.R")

# Preview restore
restore_archived(dry_run = TRUE)

# Execute restore
restore_archived(dry_run = FALSE)
```

Or manually:
```bash
mv archive/exploratory_figures/NMDS_jaccard.pdf output/figures/
```

## Best Practices

1. **Archive regularly** - Don't let `output/` become cluttered
2. **Use descriptive names** - Include script number and analysis type
3. **Commit archived files** - They document your analytical process
4. **Update archive/README.md** - Add notes about batches of archived files
5. **Don't delete** - Archive preserves work without clutter

## Example Workflow

```bash
# 1. Run analyses
Rscript scripts/3a.abundance.R
Rscript scripts/4d.diversity.R

# 2. Review outputs
ls -lh output/figures/

# 3. Open R and archive
R
> source("scripts/archive_exploratory_outputs.R")
> archive_exploratory(dry_run = TRUE)   # Preview
> archive_exploratory(dry_run = FALSE)  # Execute

# 4. Commit
git add archive/ output/
git commit -m "Archive exploratory diversity plots from 4d.diversity.R"
```

## File Naming for Archived Files

When archiving manually, use clear names:

**Format:** `{script}_{analysis}_{detail}_{date}.ext`

**Examples:**
- `3a_abundance_bootstrap_diagnostics_2025-10-21.png`
- `4d_diversity_jaccard_nmds_2025-10-21.pdf`
- `9_coral-physio_scree_all_transformations.pdf`
- `7b_species_vs_growth_full_regressions.csv`

## Questions?

See the main [archive/README.md](README.md) for complete documentation.
