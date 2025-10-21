#this file explores the taxonomic coverage of the study


#source the libraries file 
source("scripts/MRB/1.libraries.R")

#####
#Load Relevant Data
####

# Load CAFI Data
MRBcafi_df <- read_csv(
  here("data/MRB Amount/1. mrb_fe_cafi_summer_2021_v4_AP_updated_2024.csv")) %>%
  mutate(coral_id = as.factor(coral_id),
         site = as.factor(site)) %>%
  filter(!is.na(coral_id))  # Drop rows where coral_id is missing



############################
#Taxonomic Resolution 
###########################
library(dplyr)

# Select relevant taxonomic columns
taxonomic_cols <- c("phylum", "class", "order", "family", "genus", "species")

# Keep only unique taxa
unique_taxa <- MRBcafi_df %>%
  dplyr::select(all_of(taxonomic_cols)) %>%
  distinct()

# Function to determine taxonomic resolution level
get_taxonomic_resolution <- function(row) {
  resolution_levels <- c("species", "genus", "family", "order", "class", "phylum")
  for (level in resolution_levels) {
    if (!is.na(row[[level]])) {
      return(str_to_title(level))  # Capitalize first letter
    }
  }
  return("Unknown")
}

# Apply function to determine resolution level
unique_taxa <- unique_taxa %>%
  rowwise() %>%
  mutate(resolution = get_taxonomic_resolution(cur_data()))

# Define resolution order for sorting
resolution_order <- c("Species", "Genus", "Family", "Order", "Class", "Phylum", "Unknown")

# Sort taxa by resolution level
unique_taxa <- unique_taxa %>%
  mutate(resolution = factor(resolution, levels = resolution_order, ordered = TRUE)) %>%
  arrange(resolution)

# View sorted taxa
print(unique_taxa)



# Build your table
taxa_table <- unique_taxa %>%
  gt() %>%
  tab_header(title = "Taxonomic Resolution of Unique Taxa") %>%
  cols_label(
    phylum = "Phylum",
    class = "Class",
    order = "Order",
    family = "Family",
    genus = "Genus",
    species = "Species",
    resolution = "Resolution Level"
  ) %>%
  tab_options(
    table.font.size = px(14),
    column_labels.font.weight = "bold"
  )

# Define the output file paths
html_file <- here("output", "tables_mrb", "unique_taxa_table_mrb.html")
png_file  <- here("output", "figures_mrb", "unique_taxa_table_mrb.png")

# Save the table as an HTML file
gtsave(taxa_table, html_file)

# Convert the HTML file to a PNG using pagedown's chrome_print()
pagedown::chrome_print(
  input = html_file,
  output = png_file,
  format = "png"
)

#print this table as a png



# Select relevant taxonomic columns
taxonomic_cols <- c("phylum", "class", "order", "family", "genus", "species")

# Summarize total abundance per taxon
taxa_abundance <- MRBcafi_df %>%
  group_by(across(all_of(taxonomic_cols))) %>%
  summarise(total_abundance = sum(count, na.rm = TRUE), .groups = "drop")

# Determine taxonomic resolution
get_taxonomic_resolution <- function(row) {
  resolution_levels <- c("species", "genus", "family", "order", "class", "phylum")
  for (level in resolution_levels) {
    if (!is.na(row[[level]])) {
      return(str_to_title(level))
    }
  }
  return("Unknown")
}

# Apply function to determine resolution level
taxa_abundance <- taxa_abundance %>%
  rowwise() %>%
  mutate(resolution = get_taxonomic_resolution(cur_data())) %>%
  ungroup()

# Aggregate total abundance by resolution level
resolution_summary <- taxa_abundance %>%
  group_by(resolution) %>%
  summarise(
    total_taxa = n(),
    total_abundance = sum(total_abundance, na.rm = TRUE)
  )%>%
  arrange(desc(total_abundance))

# Display summary table
resolution_summary %>%
  gt() %>%
  tab_header(title = "Taxonomic Resolution vs. Abundance") %>%
  cols_label(
    resolution = "Resolution Level",
    total_taxa = "Number of Taxa",
    total_abundance = "Total Abundance"
  ) %>%
  fmt_number(columns = c(total_abundance), decimals = 2) %>%
  tab_options(
    table.font.size = px(14),
    column_labels.font.weight = "bold"
  )



# Define the correct taxonomic resolution order from highest to lowest
resolution_order <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

# Ensure resolution factor follows this order
resolution_summary <- resolution_summary %>%
  mutate(resolution = factor(resolution, levels = resolution_order, ordered = TRUE))

# Plot: Total abundance at each taxonomic resolution level
ggplot(resolution_summary, aes(x = resolution, y = total_abundance, fill = resolution)) +
  geom_bar(stat = "identity", alpha = 0.7) +
  scale_y_log10() +  # Log-transform for better visualization
  labs(
    title = "Total Abundance by Taxonomic Resolution",
    x = "Taxonomic Resolution Level",
    y = "Total Abundance (log scale)"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
  )



# Count number of unique species per order
species_per_order <- MRBcafi_df %>%
  filter(!is.na(order), !is.na(species)) %>%
  group_by(order) %>%
  summarise(n_species = n_distinct(species)) %>%
  arrange(desc(n_species))

# View the result
print(species_per_order)


