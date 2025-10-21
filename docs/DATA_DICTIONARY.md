# Data Dictionary

## CAFI Community Data

**File:** `data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv`

| Column | Type | Description |
|--------|------|-------------|
| `coral_id` | Character | Unique coral colony identifier (format: FE-POCxxx) |
| `species` | Character | Species binomial name |
| `count` | Integer | Number of individuals of this species on this coral |
| `row` | Integer | Reef row position in 9×3 grid |
| `column` | Integer | Reef column position in 9×3 grid |
| `treatment` | Integer | Coral number treatment (1, 3, or 6 colonies per patch) |
| `reef` | Character | Unique reef identifier |

**Notes:**
- Total records: 4,119
- Unique species: 119
- Unique corals: 55 (54 experimental + 1 natural)
- Sampling method: Eugenol extraction (100 mg/L, 5 min)

---

## Coral Growth Data

**File:** `data/MRB Amount/coral_growth_surface_area_change.csv`

| Column | Type | Description | Units |
|--------|------|-------------|-------|
| `coral_id` | Character | Unique coral colony identifier | - |
| `treatment` | Integer | Coral number treatment | 1, 3, or 6 |
| `reef` | Character | Unique reef identifier | - |
| `percent_alive` | Numeric | Proportion of coral alive at final survey | 0-1 |
| `delta_surface_area` | Numeric | Change in surface area | cm² |
| `delta_volume` | Numeric | Change in skeletal volume | cm³ |
| `delta_max_height` | Numeric | Change in maximum height | cm |
| `delta_interstitial` | Numeric | Change in interstitial space | cm³ |
| `size_corrected_volume_growth` | Numeric | Volume growth corrected for initial size | cm³ |
| `growth_vol_b` | Numeric | Allometric exponent from growth model | - |

**Photogrammetry Details:**
- Software: Agisoft Metashape v1.6.2
- Cameras: Canon G16 (wide-angle) or Olympus TG-5
- Scale reference: Rubik's Cube™ (5.7 cm)
- Minimum photos per colony: 120 (2×360° horizontal + 8 overhead arcs)

---

## Coral Physiology Data

**File:** `data/MRB Amount/1. amount_master_phys_data_v5.csv`

| Column | Type | Description | Units |
|--------|------|-------------|-------|
| `coral_id` | Character | Unique coral colony identifier | - |
| `treatment` | Integer | Coral number treatment | 1, 3, or 6 |
| `surface_area` | Numeric | Coral surface area (wax dipping) | cm² |
| `protein_mg_cm2` | Numeric | Protein content | mg/cm² |
| `protein_mg_cm2_se` | Numeric | Standard error of protein | mg/cm² |
| `carb_mg_cm2` | Numeric | Carbohydrate content | mg/cm² |
| `carb_mg_cm2_se` | Numeric | Standard error of carbohydrate | mg/cm² |
| `zoox_cells_cm2` | Numeric | Symbiodiniaceae cell density | cells/cm² |
| `zoox_cells_cm2_se` | Numeric | Standard error of zoox density | cells/cm² |
| `afdw_mg_cm2` | Numeric | Ash-free dry weight (tissue biomass) | mg/cm² |
| `protein_mg_ml` | Numeric | Protein concentration in slurry | mg/mL |
| `carb_mg_ml` | Numeric | Carbohydrate concentration in slurry | mg/mL |
| `zooxDensity` | Numeric | Zooxanthellae per mL slurry | cells/mL |
| `slurry_volume` | Numeric | Total tissue slurry volume | mL |

**Assay Methods:**
- **Protein:** Bicinchoninic acid (BCA) assay, BSA standards, 562 nm absorbance
- **Carbohydrate:** Phenol-sulfuric acid method, 485 nm absorbance
- **Symbiodiniaceae:** Hemocytometer counts (10× magnification, ≥200 cells, CV <10%)
- **AFDM:** 60°C dry (24h) → 550°C combust (5h)

---

## Treatment Design

| Treatment | Corals/Patch | Replicates | Total Corals |
|-----------|--------------|------------|--------------|
| 1         | 1            | 18         | 18           |
| 3         | 3            | 6          | 18           |
| 6         | 6            | 3          | 18           |

**Spatial Configuration:**
- Patch spacing: 5 m apart in 9×3 grid
- Within-patch coral spacing: ~50 cm (never touching)
- Coral size: 20-25 cm diameter (standardized)
- Depth: ~3 m (backreef)
- All corals mounted on 20×20 cm PVC plates

---

## Metadata Files

Additional documentation in `data/MRB Amount/`:

1. **README_amount_cafi_metadata_v1.xlsm** - CAFI data dictionary with taxonomic notes
2. **README_amount_physio_metadata_v6.xlsx** - Physiology assay protocols
3. **README_amount_fish_metadata_v1.xlsx** - Fish survey metadata
4. **README_amount_project_overview.docx** - Overall project description
5. **photogrammetry_metadata_v2.docx** - Photogrammetry workflow details

---

## Missing Data Codes

- `NA` - Not measured (e.g., physiology not collected for all corals)
- `0` - True zero (species absent from coral)
- Empty cell - Data not applicable

---

## Data Quality Notes

### CAFI Data
- All identifications made within 72 hours using fresh or ethanol-preserved specimens
- Cryptic taxa cross-referenced with Moorea Biocode and UC Berkeley CalPhotos
- Mesh size: 1 mm (captures organisms ≥1 mm)

### Growth Data
- 9 corals excluded from growth analysis due to:
  - Mortality (percent_alive < threshold)
  - Negative growth values
  - Missing photogrammetry data
- Final growth sample size: n = 45 colonies

### Physiology Data
- All assays run in triplicate
- Standards serially diluted on 96-well plates
- Surface area determined by paraffin wax dipping (calibrated with dowels)

---

## Contact

For questions about data or methods:

**Adrian C. Stier**
Email: astier@ucsb.edu
ORCID: 0000-0002-4704-4145
